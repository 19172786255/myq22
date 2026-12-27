import numpy as np,pandas as pd,shutil,glob
from pathlib import Path
for name in 'Dataset1 NB Mixture ZINB Type Time Kolodziejczyk Klein Zeisel'.split():
 d=Path('out')/name;d.mkdir(exist_ok=True)
 f=sorted(glob.glob(f'datasets_{name}*true_data.csv'))[0]
 shutil.copyfile(f,d/'true_data.csv')
 a=pd.read_csv(f,index_col=0)
 x=a.to_numpy()
 assert a.index.is_unique and a.columns.is_unique and np.isfinite(x).all() and x.min()>=0
 ids=np.random.default_rng(42).permutation(np.flatnonzero(x>0))
 print(name,x.shape,len(ids),flush=True)
 for p in (10,20,30,40):
  b=x.copy();b.flat[ids[:round(len(ids)*p/100)]]=0
  pd.DataFrame(b,index=a.index,columns=a.columns).to_csv(d/f'dropout{p}.csv')
