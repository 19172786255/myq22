from original import *
def old_graph(raw, seed):
    """Build one graph for a target group from the complementary raw genes."""
    detected = (raw > 0).float()
    centered = detected - detected.mean(0)
    u, s, _ = randomized_svd(centered.numpy(), min(24, *centered.shape), random_state=seed)
    z = torch.from_numpy(u * np.sqrt(s))
    depth = detected.sum(1, keepdim=True).log1p()
    similarity = (.59 * cosine(z) + .26 * cosine(raw.sqrt())
                  + .15 * cosine(centered) - .20 * (depth - depth.T).abs())
    similarity.fill_diagonal_(-torch.inf)
    scores, neighbors = similarity.topk(min(32, len(raw) - 1), dim=1)
    return neighbors, (scores / .10).softmax(1), F.pad(F.normalize(z, dim=1), (0, 24 - z.shape[1]))

import sys
DATA=next((Path('../data') if Path('../data').exists() else Path('../myq22/data')).glob('*dropout*.csv'))
def prepare(seed):
    x=torch.from_numpy(read_counts(DATA)[0])
    labels=np.random.default_rng(seed).permutation(x.shape[1])%6
    for i in range(7):
        file=Path(f'cache/{seed}_{i}.pt')
        if file.exists():continue
        raw=x[:,np.flatnonzero(labels!=i)].contiguous()
        graph=group_graph(raw,seed)
        torch.save((graph,old_graph(raw,seed) if i<6 else None),file.with_suffix('.tmp'))
        file.with_suffix('.tmp').replace(file)
if __name__=='__main__':prepare(int(sys.argv[1]))
