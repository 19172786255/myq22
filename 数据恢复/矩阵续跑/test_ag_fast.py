import numpy as np,pandas as pd,time,warnings
from pathlib import Path
from ag_fast import optimized_source
warnings.filterwarnings('ignore',category=FutureWarning)
raw=Path('AGImpute/StatisticalLearningModule.py').read_text()
def run(src,a,labels):
    ns={}
    exec(src.replace('    diffupsum = []','    global captured\n    captured = ar_proba_data.copy()\n    diffupsum = []'),ns)
    fai=(a.values==0).mean()
    k=.2/(1.2-fai)
    t=time.perf_counter()
    idx=ns['distinguishdropoutevent'](a,fai,k,labels,20)
    return ns['captured'],idx,time.perf_counter()-t
for dtype in ('float32','float64'):
    a=pd.read_csv('../myq22/数据恢复/Dataset1/dropout30.csv',index_col=0,nrows=128).T.iloc[:90].astype(dtype)
    labels=np.arange(len(a))%3
    x,i,t=run(raw,a,labels)
    y,j,u=run(optimized_source(),a,labels)
    assert np.array_equal(x,y) and i==j
    print(dtype,x.shape,len(i),t,u)
