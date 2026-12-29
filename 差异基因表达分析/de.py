import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from matrices import *
from itertools import combinations
from scipy.stats import mannwhitneyu,false_discovery_control
from concurrent.futures import ProcessPoolExecutor
out=root/'差异基因表达分析'
def path(t):
    n,m,p=t
    return out/'逐基因结果'/n/f'{p:02d}_{m}.npz'
def contrasts(n):
    return list(combinations(sorted(np.unique(info(n)[2])),2))
def run(t):
    n,m,p=t
    f=path(t)
    if f.exists():return
    g,c,y=info(n)
    x=read(*t)
    groups=sorted(np.unique(y))
    mean={a:x[:,y==a].mean(1) for a in groups}
    z=np.log1p(x)
    stats=[]
    for a,b in contrasts(n):
        # a is reference, positive logFC means higher expression in b
        fc=np.log2((1+mean[b])/(1+mean[a]))
        pv=[]
        for start in range(0,len(g),256):
            h=z[start:start+256]
            pv.extend(mannwhitneyu(h[:,y==b],h[:,y==a],axis=1,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue)
        q=false_discovery_control(pv,method='bh')
        stats.append((fc,pv,q))
    s=np.asarray(stats)
    assert np.isfinite(s).all() and s.shape==(len(contrasts(n)),3,len(g))
    f.parent.mkdir(parents=True,exist_ok=True)
    tmp=f.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,genes=g,contrasts=np.array(contrasts(n)),log2FC=s[:,0],pvalue=s[:,1],FDR=s[:,2],DE=(abs(s[:,0])>=.5)&(s[:,2]<.05))
    tmp.replace(f)
    print(n,m,p,flush=True)
if __name__=='__main__':
    jobs=[t for n in names for t in tasks(n)]
    assert len(jobs)==585
    with ProcessPoolExecutor(max_workers=3) as pool:
        list(pool.map(run,jobs))
