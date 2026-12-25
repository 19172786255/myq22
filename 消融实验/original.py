# %pip install numpy pandas scikit-learn torch
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","2")
os.environ.setdefault("OMP_NUM_THREADS","2")
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.utils.extmath import randomized_svd
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits
import torch
from torch import nn
from torch.nn import functional as F

COUNT_PATH = Path("Zeisel_dropout_40_gene_cell.csv")
if not COUNT_PATH.is_file():
    COUNT_PATH = Path("upload") / COUNT_PATH
OUTPUT_DIR = Path("Sanqi_CGCG_Run")  # 复跑时改用新目录。
EPOCHS = 42
GROUPS = 6
SEED = 42
RUN_EVALUATION = False
def read_counts(path):
    frame = pd.read_csv(path, index_col=0)
    raw = frame.to_numpy(dtype=np.float64).T
    if (min(raw.shape) < 2 or not np.isfinite(raw).all() or (raw < 0).any()
            or (raw != np.floor(raw)).any() or (raw != raw.astype(np.float32)).any()):
        raise ValueError("Expected a finite nonnegative integer gene-by-cell matrix.")
    if not frame.index.is_unique or not frame.columns.is_unique:
        raise ValueError("Duplicate count identifiers.")
    return raw.astype(np.float32, order="C"), frame.index.to_numpy(str), frame.columns.to_numpy(str)

def cosine(features):
    unit = F.normalize(features, dim=1)
    return unit @ unit.T

def group_graph(raw, seed):
    """Pure co-clustering frequency graph; no access to target genes or truth."""
    n, g = raw.shape
    rng = np.random.default_rng(seed)
    counts = np.zeros((n,n), dtype=np.uint8)
    k_schedule = [5,10,15,20]
    repeats = 20
    size = max(1, int(np.ceil(.8*g)))
    for t in range(repeats):
        chosen = rng.choice(g,size,replace=False)
        f = np.arcsinh(raw[:,chosen].numpy())
        f -= f.mean(0)
        u, sv, _ = randomized_svd(f, min(24,*f.shape), random_state=seed+t)
        embedding = u*sv
        k = min(k_schedule[t % len(k_schedule)], n-1)
        labels = KMeans(n_clusters=k, n_init=5, random_state=seed+t).fit_predict(embedding)
        counts += (labels[:,None] == labels[None,:])
    np.fill_diagonal(counts,0)
    c = torch.from_numpy(counts.astype(np.float32)/repeats)
    # Stable seeded random tie breaking, not a second feature similarity.
    order = torch.from_numpy(rng.permutation(n))
    vals, idx = c[:,order].topk(min(32,n-1), dim=1)
    neighbors = order[idx]
    # Mask own cell even for all-zero rows; it has weight zero.
    vals = vals.masked_fill(neighbors == torch.arange(n)[:,None],0.)
    edges = vals / vals.sum(1,keepdim=True).clamp_min(1e-8)
    # Keep the original binary-SVD keys used only by Query-Key retrieval.
    d = (raw>0).float()
    centered = d - d.mean(0)
    u, sv, _ = randomized_svd(centered.numpy(), min(24,*centered.shape), random_state=seed)
    z = torch.from_numpy(u*np.sqrt(sv))
    print(f"graph: n={n} genes={g} mean positive retained={float((edges>0).sum(1).float().mean()):.2f} isolated={int((edges.sum(1)==0).sum())}",flush=True)
    return neighbors, edges, F.pad(F.normalize(z,dim=1),(0,24-z.shape[1]))

def build_groups(x, number, seed):
    groups = np.random.default_rng(seed).permutation(x.shape[1]) % min(number, x.shape[1])
    batches = []
    for label in np.unique(groups):
        targets = np.flatnonzero(groups == label)
        context = np.flatnonzero(groups != label)
        raw = x[:, context].contiguous()
        neighbors, edge, keys = group_graph(raw, seed)
        depth = torch.cat(((raw.clamp(max=32).sum(1, keepdim=True) + 1).log() - 8,
                           (raw.sum(1, keepdim=True) + 1).log() - 8,
                           (raw > 0).float().mean(1, keepdim=True) - .4), dim=1)
        batches.append((targets, context, torch.asinh(raw), depth, neighbors, edge, keys))
    return batches
class Sanqi(nn.Module):
    """One shared Mixer, graph retrieval and censored count decoder."""
    def __init__(self, x, retain):
        super().__init__()
        genes = x.shape[1]
        frequency = (x > 0).float().mean(0)
        average = (x.mean(0) / frequency.clamp_min(1e-7)).clamp_min(1)
        self.register_buffer("frequency", frequency)
        self.register_buffer("mean", average)
        self.register_buffer("prevalence_logit", torch.logit((frequency / retain).clamp(.004, .985)))
        self.register_buffer("amount_weight", (average / average.median()).pow(.35).clamp(.5, 20))
        self.context = nn.Linear(genes, 256)
        self.token_norm = nn.LayerNorm(16)
        self.channel_norm = nn.LayerNorm(16)
        self.token = nn.Sequential(nn.Linear(16, 32), nn.GELU(), nn.Linear(32, 16))
        self.channel = nn.Sequential(nn.Linear(16, 32), nn.GELU(), nn.Linear(32, 16))
        self.latent = nn.Sequential(nn.LayerNorm(256), nn.Linear(256, 96), nn.GELU())
        self.depth = nn.Linear(3, 96)
        self.query = nn.Linear(96, 16, bias=False)
        self.key = nn.Linear(24, 16, bias=False)
        nn.init.zeros_(self.query.weight)
        self.decoder = nn.Linear(96, 2 * genes)
        nn.init.zeros_(self.decoder.weight)
        nn.init.zeros_(self.decoder.bias)
        self.graph_strength = nn.Parameter(torch.tensor(-1.5))
        self.retain = retain

    def encode(self, count_features, depth, context):
        # Select projection columns for the context genes. The raw matrix stays intact.
        h = F.linear(count_features, self.context.weight[:, context], self.context.bias)
        h = h.reshape(-1, 16, 16)
        h = h + self.token(self.token_norm(h).transpose(1, 2)).transpose(1, 2)
        h = h + self.channel(self.channel_norm(h))
        return self.latent(h.flatten(1)) + self.depth(depth)

    def forward(self, x, group, rows):
        targets, context, raw, depth, neighbors, edge, keys = group
        donors = neighbors[rows]
        z = self.encode(raw[rows], depth[rows], context)
        peer = keys[donors]
        logits = torch.einsum("bd,bkd->bk", self.query(z), self.key(peer)) * .25
        valid = edge[rows] > 0
        score = edge[rows].clamp_min(1e-8).log() + logits.clamp(-3, 3)
        # Finite sentinel + explicit mask avoids NaN for isolated cells.
        weight = score.masked_fill(~valid, -1e9).softmax(1) * valid
        weight = weight / weight.sum(1,keepdim=True).clamp_min(1e-8)
        value = x[donors[..., None], targets]
        detected = (value > 0).float()
        local_p = (weight[..., None] * detected).sum(1)
        local_m = (weight[..., None] * value).sum(1)
        frequency = self.frequency[targets]
        base = self.mean[targets]
        isolated = ~valid.any(1,keepdim=True)
        local_p = torch.where(isolated,frequency,local_p)
        local_m = torch.where(isolated,frequency*base,local_m)
        alpha = self.graph_strength.sigmoid()
        empirical_p = ((.7 * local_p + .3 * frequency) / self.retain).clamp(.004, .985)
        empirical_m = (local_m + .15 * base) / (local_p + .15)
        indices = np.concatenate((targets, targets + x.shape[1]))
        p, m = F.linear(z, self.decoder.weight[indices], self.decoder.bias[indices]).chunk(2, 1)
        offset_p = self.prevalence_logit[targets].lerp(torch.logit(empirical_p), alpha)
        offset_m = base.log().lerp(empirical_m.clamp_min(.2).log(), alpha)
        return (offset_p + p).sigmoid(), offset_m + 5 * torch.tanh(m / 5)
def calibrated_estimate(p, log_m, r, frequency, sigma, energy):
    anchor = (frequency / r).clamp(max=.995)
    weight = (.65 * (anchor - .8) / .2).clamp(0, .65)
    p = p.lerp(anchor, weight)
    q = (1-r)*p/(1-r*p)
    m = log_m.exp()
    expected = q*m*(1.5*q+m/(m+10)).clamp(max=1)
    quantile = (1-.5/q.clamp_min(.001)).clamp(.001,.999)
    median = torch.where(q > .5, (log_m - .5*sigma.square() +
                         sigma*torch.special.ndtri(quantile)).exp().clamp_min(1),0.)
    return expected.lerp(median,.25/(1+(energy/7).square()))

def moments(x):
    d = x > 0
    n = d.sum(0).clamp_min(1)
    log_x = x.clamp_min(1).log()
    mu = (log_x*d).sum(0)/n
    sigma = (((log_x-mu).square()*d).sum(0)/n).sqrt().clamp(.25,2.)
    return sigma, x.square().mean(0).sqrt()

def predict_with_residual(model, x, groups, r):
    sigma, energy = moments(x)
    prediction = x.numpy().copy()
    with torch.no_grad():
        for group in groups:
            target, _, _, _, neighbors, edges, _ = group
            ps, ms = [], []
            for rows in torch.arange(len(x)).split(192):
                p, log_m = model(x,group,rows)
                ps.append(p)
                ms.append(log_m.exp())
            p, m = torch.cat(ps), torch.cat(ms)
            y = x[:,target]
            present = (y>0).float()
            residual_m = (y-m)*present
            residual_p = present-r*p
            for rows in torch.arange(len(x)).split(192):
                peers = neighbors[rows]
                weights = edges[rows][...,None]
                occupancy = (p[rows]+.32*(weights*residual_p[peers]).sum(1)).clamp(.001,.999)
                support = (weights*present[peers]).sum(1)
                shift = (weights*residual_m[peers]).sum(1)/(support+.20)
                amount = m[rows]+.40*torch.clamp(shift,-.55*m[rows],.55*m[rows])
                estimate = calibrated_estimate(occupancy,amount.log(),r,
                                                model.frequency[target],sigma[target],energy[target])
                ix = np.ix_(rows.numpy(),target)
                prediction[ix] = torch.where(y[rows]>0,y[rows],estimate).numpy()
    return prediction

def train(count_path, out, epochs=42, n_groups=6, seed=42):
    torch.set_num_threads(3)
    torch.manual_seed(seed)
    count, genes, cells = read_counts(count_path)
    x = torch.from_numpy(count)
    r = float(np.clip(np.quantile((count > 0).mean(0), .995) + .02, .50, .97))
    with threadpool_limits(limits=3):
        groups = build_groups(x, n_groups, seed)
    model = Sanqi(x, r)
    opt = torch.optim.AdamW(model.parameters(), lr=.0015, weight_decay=.07)
    schedule = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs, eta_min=.0004)
    for epoch in range(epochs):
        total = 0.
        for i in torch.randperm(len(groups)):
            group = groups[int(i)]
            target = group[0]
            for rows in torch.randperm(len(x)).split(192):
                y = x[rows[:, None], target]
                d = (y > 0).float()
                p, log_mean = model(x, group, rows)
                base = model.mean[target]
                occurrence = F.binary_cross_entropy(r * p, d)
                amount = ((log_mean.exp() * d - y * log_mean) / base *
                          model.amount_weight[target]).mean()
                loss = occurrence + amount
                opt.zero_grad(set_to_none=True)
                loss.backward()
                nn.utils.clip_grad_norm_(model.parameters(), 5., error_if_nonfinite=True)
                opt.step()
                total += loss.detach().item()
        schedule.step()
        if epoch == 0 or (epoch + 1) % 5 == 0 or epoch + 1 == epochs:
            print(f"epoch={epoch + 1} objective_sum={total:.5f}", flush=True)
    model.eval()
    prediction = predict_with_residual(model, x, groups, r)
    if not np.isfinite(prediction).all() or (prediction < 0).any():
        raise FloatingPointError("Invalid prediction.")
    root = Path(out)
    root.mkdir(parents=True, exist_ok=False)
    f = root / "final_prediction.npz"
    np.savez_compressed(f, prediction=prediction, genes=genes, cells=cells)
    torch.save({"model": model.state_dict(), "seed": seed, "groups": n_groups, "retention": r},
               root / "model.pt")
    (root / "manifest.json").write_text(json.dumps({
        "prediction_sha256": hashlib.sha256(f.read_bytes()).hexdigest(),
        "count_sha256": hashlib.sha256(Path(count_path).read_bytes()).hexdigest(),
        "seed": seed, "epochs": epochs, "groups": n_groups, "retention": r,
        "graph": "CGCG", "gene_sample": .8, "cluster_repeats": 20, "cluster_k": [5,10,15,20],
    }, indent=2))
    pd.DataFrame(prediction.T, index=genes, columns=cells).to_csv(root / "imputed_gene_by_cell.csv")
    return f

