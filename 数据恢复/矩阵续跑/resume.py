import numpy as np,pandas as pd,os,sys,tempfile,random,subprocess
from pathlib import Path
data=Path('../myq22/数据恢复')
def run(m,f,a,t):
 if m=='SAVER-null':
  subprocess.run(['r/bin/Rscript','code/saver_null.R',str(f),t],check=True)
  return np.fromfile(t+'/result').reshape(a.shape,order='F')
 if m in ('ALRA','DrImpute'):
  subprocess.run(['r/bin/Rscript','code/replacements.R',m,str(f),t],check=True)
  return np.fromfile(t+'/result').reshape(a.shape,order='F')
 if m in ('AGImpute','scDDI','scImpute'):raise ValueError('Retired method')
 if m not in ("CCI","DeepImpute"):
  from others import run as other
  result=other(m,a,f)
  if isinstance(result,pd.DataFrame):assert result.index.equals(a.index) and result.columns.equals(a.columns)
  return result
 if m=='DeepImpute':
  import tensorflow as tf
  tf.keras.utils.set_random_seed(42)
  src=Path('deepimpute/deepimpute/multinet.py').read_text().replace('from keras','from tensorflow.keras').replace('import keras.losses','from tensorflow.keras import losses').replace('Adam(lr=','Adam(learning_rate=')
  ns={}
  exec(src,ns)
  net=ns['MultiNet'](ncores=1,output_prefix=t,seed=42,verbose=0)
  net.fit(a.T,genes_to_impute=list(a.index[a.var(axis=1)>0]))
  v=net.predict(a.T).T
  assert v.index.equals(a.index) and v.columns.equals(a.columns)
  return v.values
 subprocess.run(['r/bin/Rscript','process.R',m,str(f),t],check=True)
 dp=np.fromfile(t+'/result').reshape(a.shape,order='F')
 return dp
m,name,p=sys.argv[1:]
import fcntl
Path('locks').mkdir(exist_ok=True)
lock=open(f'locks/{m}_{name}_{p}','a')
try:
 fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
except BlockingIOError:
 print('Already running',m,name,p)
 sys.exit(0)
if Path(f'pred/{m}_{name}_{p}.npy').exists() or (data/name/'插补矩阵'/(p+'%')/(m+'.npz')).exists():
 sys.exit(0)
np.random.seed(42);random.seed(42)
f=data/name/f'dropout{p}.csv'
a=pd.read_csv(f,index_col=0).astype(float)
with tempfile.TemporaryDirectory(dir='.') as t:
 v=np.asarray(run(m,f,a,t),float)
 assert v.shape==a.shape and np.isfinite(v).all()
 np.save(t+'/v.npy',v)
 Path(t+'/v.npy').replace(f'pred/{m}_{name}_{p}.npy')
print('DONE',m,name,p)
