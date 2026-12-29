import sys,os
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
sys.modules['tensorflow']=None
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'差异基因表达分析'))
from matrices import *
import scanpy as sc
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr,kendalltau
from sklearn.decomposition import PCA
from itertools import combinations
sc.settings.n_jobs=1
out=root/'轨迹推断'
def time_info(n):
    genes,c,y=info(n)
    if n=='Klein':
        times=np.array([int(i.split('_')[1][1:]) for i in c])
        assert np.array_equal(times,np.array([0,2,4,7])[y.astype(int)-1])
    else:
        times=np.array([int(i[:-1]) for i in y])
        assert n=='Time' and set(times)=={0,12,24,36,72,96}
    anchors=np.random.default_rng(42).choice(np.flatnonzero(times==0),5,replace=False)
    return c,times,anchors
def path(t,fixed=False):
    n,m,p=t
    return out/('统一近邻拟时序' if fixed else '逐细胞拟时序')/n/f'{p:02d}_{m}.csv.gz'
def run(t,common=None):
    n,m,p=t
    f=path(t,common is not None)
    if f.exists():return
    c,time,anchors=time_info(n)
    x=np.log1p(read(*t).T)
    pcs=PCA(n_components=30,svd_solver='randomized',random_state=42).fit_transform(x)
    ad=sc.AnnData(pcs.copy(),obs=pd.DataFrame(index=c))
    ad.obsm['X_pca']=pcs
    for k in ([common] if common is not None else [30,60,120,240,480,len(c)-1]):
        sc.pp.neighbors(ad,n_neighbors=k,use_rep='X_pca',n_pcs=30,random_state=42)
        if connected_components(ad.obsp['connectivities'],directed=False,return_labels=False)==1:break
    else:raise ValueError(t)
    sc.tl.diffmap(ad,n_comps=15,random_state=42)
    d={}
    for j,a in enumerate(anchors,1):
        ad.uns['iroot']=int(a)
        sc.tl.dpt(ad,n_dcs=10,n_branchings=0)
        v=ad.obs.dpt_pseudotime.to_numpy(copy=True)
        assert np.isfinite(v).all() and v[a]==0 and v.max()==1
        d['root'+str(j)]=v
    pt=np.median(np.stack(list(d.values())),axis=0)
    assert np.isfinite(pt).all() and np.ptp(pt)>0
    dc=ad.obsm['X_diffmap']
    table=pd.DataFrame(dict(cell=c,time=time,k=k,DPT=pt,DC1=dc[:,1],DC2=dc[:,2],**d))
    f.parent.mkdir(parents=True,exist_ok=True)
    tmp=f.with_suffix('.part.gz')
    table.to_csv(tmp,index=False,compression='gzip')
    tmp.replace(f)
    print(n,m,p,k,spearmanr(pt,time).statistic,flush=True)
def fixed_run(n):
    jobs=list(tasks(n))
    common=max(int(pd.read_csv(path(t),nrows=1).k.iloc[0]) for t in jobs)
    for t in jobs:
        if path(t,True).exists():
            assert int(pd.read_csv(path(t,True),nrows=1).k.iloc[0])==common
            continue
        if int(pd.read_csv(path(t),nrows=1).k.iloc[0])==common:
            import shutil
            path(t,True).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(path(t),path(t,True))
        else:run(t,common)
if __name__=='__main__':
    for n in sys.argv[1:] or ['Time','Klein']:
        for t in tasks(n):run(t)
        fixed_run(n)
