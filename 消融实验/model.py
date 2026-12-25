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

from graphs import DATA
import sys,time
mode,seed=sys.argv[1],int(sys.argv[2])
def graph(i):
    cg,old=torch.load(f"cache/{seed}_{i}.pt")
    if mode=="A2":return old
    if mode=="Hybrid":
        w=torch.zeros(len(cg[0]),len(cg[0]))
        for n,e,_ in (cg,old):w.scatter_add_(1,n,e*.5)
        v,j=w.topk(32,dim=1)
        return j,v/v.sum(1,keepdim=True),cg[2]
    return cg

def build_groups(x, number, seed):
    groups = np.random.default_rng(seed).permutation(x.shape[1]) % min(number, x.shape[1])
    batches = []
    for label in np.unique(groups):
        targets = np.flatnonzero(groups == label)
        context = np.flatnonzero(groups != (6 if mode=="A3" else label))
        raw = x[:, context].contiguous()
        neighbors, edge, keys = graph(6 if mode=="A3" else label) if mode!="A1" else (None,None,None)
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
        if mode=="A5":
            rng_state=torch.get_rng_state()
            nn.Linear(96, 2*genes)
            after_decoder=torch.get_rng_state()
            torch.set_rng_state(rng_state)
        self.decoder = nn.Linear(96, genes if mode=="A5" else 2 * genes)
        if mode=="A5":torch.set_rng_state(after_decoder)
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
        z = self.encode(raw[rows], depth[rows], context)
        frequency = self.frequency[targets]
        base = self.mean[targets]
        if mode=="A1":
            offset_p=self.prevalence_logit[targets]
            offset_m=base.log()
        else:
            donors=neighbors[rows]
            weight=edge[rows]
            valid=weight>0
            if mode!="A4":
                logits = torch.einsum("bd,bkd->bk", self.query(z), self.key(keys[donors])) * .25
                score=logits.clamp(-3,3)
                if mode!="NoPrior":score=score+weight.clamp_min(1e-8).log()
                weight=score.masked_fill(~valid,-1e9).softmax(1)*valid
                weight=weight/weight.sum(1,keepdim=True).clamp_min(1e-8)
            value=values[int(targets[0])].index_select(0,donors.flatten()).view(len(rows),32,-1)
            local_p=torch.bmm(weight[:,None],(value>0).float()).squeeze(1)
            local_m=torch.bmm(weight[:,None],value).squeeze(1)
            isolated=~valid.any(1,keepdim=True)
            local_p=torch.where(isolated,frequency,local_p)
            local_m=torch.where(isolated,frequency*base,local_m)
            alpha=self.graph_strength.sigmoid()
            if mode=="A5":
                baseline=frequency*base
                offset=(baseline.lerp(local_m,alpha)/self.retain).clamp_min(.001).log()
                m=F.linear(z,self.decoder.weight[targets],self.decoder.bias[targets])
                return None,offset+5*torch.tanh(m/5)
            empirical_p=((.7*local_p+.3*frequency)/self.retain).clamp(.004,.985)
            empirical_m=(local_m+.15*base)/(local_p+.15)
            offset_p=self.prevalence_logit[targets].lerp(torch.logit(empirical_p),alpha)
            offset_m=base.log().lerp(empirical_m.clamp_min(.2).log(),alpha)
        indices = np.concatenate((targets, targets + x.shape[1]))
        p, m = F.linear(z, self.decoder.weight[indices], self.decoder.bias[indices]).chunk(2, 1)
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

def train(count_path, out, epochs=42, n_groups=6, seed=42):
    torch.set_num_threads(1)
    torch.manual_seed(seed)
    count, genes, cells = read_counts(count_path)
    x = torch.from_numpy(count)
    r = float(np.clip(np.quantile((count > 0).mean(0), .995) + .02, .50, .97))
    with threadpool_limits(limits=1):
        groups = build_groups(x, n_groups, seed)
    global values
    values={int(g[0][0]):x[:,g[0]].contiguous() for g in groups}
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
                occurrence = F.binary_cross_entropy(r * p, d) if p is not None else 0.
                amount = ((log_mean.exp() * (d if p is not None else r) - y * log_mean) / base *
                          model.amount_weight[target]).mean()
                loss = occurrence + amount
                opt.zero_grad(set_to_none=True)
                loss.backward()
                nn.utils.clip_grad_norm_(model.parameters(), 5., error_if_nonfinite=True)
                opt.step()
                total += loss.detach().item()
        schedule.step()
        if epoch < 3 or (epoch + 1) % 5 == 0 or epoch + 1 == epochs:
            print(time.time(),f"epoch={epoch + 1} objective_sum={total:.5f}", flush=True)
    model.eval()
    return model,x,groups,r,genes,cells
