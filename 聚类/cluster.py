"""Run from this directory with the versions in requirements.txt."""
import os,sys
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
# Only UMAP is used, not parametric UMAP.
sys.modules['tensorflow']=None
from pathlib import Path
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import hashlib
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score,silhouette_score
from sklearn.metrics.cluster import contingency_matrix
base=Path('../数据恢复')
sc.settings.n_jobs=1
metrics=['ARI','JI','NMI','PS','SW']
def scores(y,p,z):
    c=contingency_matrix(y,p)
    def pairs(a):return (a*(a-1)//2).sum()
    tp=pairs(c)
    den=pairs(c.sum(0))+pairs(c.sum(1))-tp
    return np.array([adjusted_rand_score(y,p),tp/den if den else 0.,
        normalized_mutual_info_score(y,p),c.max(0).sum()/c.sum(),silhouette_score(z,y)])
@lru_cache(None)
def labels(n):
    tab=pd.read_csv(Path('标签')/(n+'.csv'),dtype=str)
    cells=tab.cell.to_numpy(str)
    y=np.unique(tab.label,return_inverse=True)[1]
    genes=pd.read_csv(base/n/'true_data.csv',index_col=0,usecols=[0]).index.to_numpy(str)
    assert len(set(cells))==len(cells) and len(set(genes))==len(genes)
    return cells,genes,y
def tasks():
    tab=pd.read_csv(base/'矩阵清单.csv',dtype=str)
    assert len(tab)==540 and tab['状态'].eq('已归档').all()
    for n,g in tab.groupby('数据集'):
        yield n,'True',0,base/n/'true_data.csv',None
        for rate in [10,20,30,40]:
            h=g[g['遮蔽率']==str(rate)+'%']
            assert len(h)==h['方法'].nunique()==15 and h['输入SHA256'].nunique()==1
            yield n,'Dropout',rate,base/n/f'dropout{rate}.csv',h.iloc[0]['输入SHA256']
            for _,r in h.iterrows():
                yield n,r['方法'],rate,base/r['路径'],r['预测SHA256']
def output(t):
    n,m,p,*_=t
    return Path('聚类结果')/n/f'{p:02d}_{m}.npz'
def run(t):
    n,m,p,f,h=t
    dest=output(t)
    cells,genes,y=labels(n)
    if f.suffix=='.npz':
        with np.load(f,allow_pickle=False) as a:
            assert np.array_equal(a['genes'],genes) and np.array_equal(a['cells'],cells)
            v=a['prediction']
        digest=hashlib.sha256(v.tobytes()).hexdigest()
    else:
        a=pd.read_csv(f,index_col=0)
        assert np.array_equal(a.index.to_numpy(str),genes) and np.array_equal(a.columns.to_numpy(str),cells)
        v=a.values
        digest=hashlib.sha256(f.read_bytes()).hexdigest()
    assert (h is None or digest==h) and v.shape==(len(genes),len(cells)) and np.isfinite(v).all(),f
    if dest.exists():
        with np.load(dest,allow_pickle=False) as old:
            assert old['sha256'].item()==digest and np.array_equal(old['cells'],cells) and np.array_equal(old['y'],y)
        return
    ad=sc.AnnData(v.T.copy(),obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=genes))
    sc.pp.normalize_total(ad,target_sum=1e4)
    sc.pp.log1p(ad)
    assert np.isfinite(ad.X).all(),f
    sc.pp.neighbors(ad,n_neighbors=5,n_pcs=40,use_rep='X')
    sc.tl.umap(ad,random_state=0)
    z=ad.obsm['X_umap']
    k=len(np.unique(y))
    pred=KMeans(n_clusters=k,random_state=1,n_init=10).fit_predict(z)
    val=scores(y,pred,z)
    assert np.isfinite(val).all() and len(np.unique(pred))==k
    dest.parent.mkdir(parents=True,exist_ok=True)
    temp=dest.with_suffix('.part.npz')
    np.savez_compressed(temp,cells=cells,y=y,cluster=pred,umap=z,scores=val,sha256=digest)
    temp.replace(dest)
    print(n,m,p,val.round(3),flush=True)
if __name__=='__main__':
    jobs=list(tasks())
    assert len(set(map(output,jobs)))==585
    jobs.sort(key=lambda t: -len(labels(t[0])[0]))
    with ProcessPoolExecutor(max_workers=4,mp_context=get_context('spawn')) as pool:
        futures=[pool.submit(run,t) for t in jobs]
        for f in futures:f.result()
