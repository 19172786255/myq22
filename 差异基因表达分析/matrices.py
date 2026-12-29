from pathlib import Path
import hashlib
import pandas as pd
import numpy as np
from functools import lru_cache
root=Path(__file__).resolve().parents[1]
base=root/'数据恢复'
tab=pd.read_csv(base/'矩阵清单.csv',dtype=str)
names=['Dataset1','Mixture','NB','ZINB','Type','Time','Kolodziejczyk','Klein','Zeisel']
methods=list(tab['方法'].unique())
def tasks(n):
    yield n,'True',0
    for p in [10,20,30,40]:
        yield n,'Dropout',p
        for m in methods:yield n,m,p
@lru_cache(None)
def info(n):
    a=pd.read_csv(root/'聚类'/'标签'/(n+'.csv'),dtype=str)
    genes=pd.read_csv(base/n/'true_data.csv',usecols=[0],index_col=0).index.to_numpy(str)
    return genes,a.cell.to_numpy(str),a.label.to_numpy(str)
def read(n,m,p):
    g,c,_=info(n)
    rows=tab[(tab.数据集==n)&(tab.遮蔽率==str(p)+'%')]
    if m in ['True','Dropout']:
        f=base/n/('true_data.csv' if not p else f'dropout{p}.csv')
        if p:assert hashlib.sha256(f.read_bytes()).hexdigest()==rows.iloc[0].输入SHA256
        a=pd.read_csv(f,index_col=0)
        assert np.array_equal(g,a.index.astype(str)) and np.array_equal(c,a.columns)
        x=a.to_numpy(dtype=float,copy=True)
    else:
        r=rows[rows.方法==m].iloc[0]
        with np.load(base/r.路径,allow_pickle=False) as a:
            assert np.array_equal(a['genes'],g) and np.array_equal(a['cells'],c)
            x=a['prediction']
        assert hashlib.sha256(x.tobytes()).hexdigest()==r.预测SHA256
    assert x.shape==(len(g),len(c)) and np.isfinite(x).all() and x.min()>=0 and x.sum(0).min()>0
    return x*(1e4/x.sum(0))
