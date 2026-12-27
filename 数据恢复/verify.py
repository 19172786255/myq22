import pandas as pd,numpy as np,json
from pathlib import Path
import hashlib
for d in Path('out').iterdir():
 if not d.is_dir():continue
 a=pd.read_csv(d/'true_data.csv',index_col=0)
 x=a.values;prev=np.zeros_like(x,bool)
 for p in (10,20,30,40):
  b=pd.read_csv(d/f'dropout{p}.csv',index_col=0)
  assert a.index.equals(b.index) and a.columns.equals(b.columns)
  m=(b.values==0)&(x>0)
  assert m.sum()==round((x>0).sum()*p/100) and (m|~prev).all() and np.array_equal(b.values[~m],x[~m])
  prev=m
 print(d.name,'ok')
