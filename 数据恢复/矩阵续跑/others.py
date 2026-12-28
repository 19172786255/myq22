import numpy as np,pandas as pd,sys,os,json,tempfile
from pathlib import Path
def run(m,a,f):
 x=a.values.copy()
 if m=='kNN-smoothing':
  sys.path.insert(0,'knn-smoothing')
  from knn_smooth import knn_smoothing
  return knn_smoothing(x,15,seed=42)
 if m=='MAGIC':
  import magic
  return magic.MAGIC(random_state=42,n_jobs=1).fit_transform(a.T).T
 if m=='GE-Impute':
  sys.path.insert(0,'GE-Impute/src')
  from SCIMP.Impute import GraphBuild,trainCellEmbeddings,imputation
  g=GraphBuild(a)
  return imputation(a,trainCellEmbeddings(g,Seed=42),g)
 if m=='FRMC':
  np.float=float
  sys.path.insert(0,'FRMC')
  from FRMC import FRMC
  z=x.T
  v=FRMC(z,1/np.linalg.norm(z,2),1.2172+1.8588*np.mean(z>0),method='fullSVT')[0]
  v[v<=1e-4]=0
  return v.T
 if m=='AutoClass':
  import tensorflow as tf
  tf.keras.utils.set_random_seed(42)
  sys.path.insert(0,'AutoClass/AutoClass')
  from AutoClass import AutoClassImpute
  return AutoClassImpute(x.T)['imp'].T
 if m=='I-Impute':
  sys.path.insert(0,'I-Impute')
  import iimpute.iimpute as module
  s=Path('I-Impute/iimpute/iimpute.py').read_text()
  i=s.index('            non_self_dist =');j=s.index('            lasso =',i)
  s=s[:i]+"""            active=np.flatnonzero(row)
            active=active[active!=index]
            X=remained_data[:,active]*row[active]*(1-D[:,active])
            if not len(active):
                imputed_data[:,index]=Y.mean()
                continue
"""+s[j:]
  exec(s,module.__dict__)
  return module.IImpute().impute(a)
 if m=='AcImpute':
  sys.path.insert(0,'AcImpute/AcImpute')
  import AcImpute as module
  s=Path('AcImpute/AcImpute/AcImpute.py').read_text()
  i=s.index('            data_imputed_g = np.empty');j=s.index('            data_imputed_end =',i)
  s=s[:i]+"""            data_imputed_g = np.zeros_like(data_imputed_pre,dtype=float)
            for i in range(len(diff_op_t)):
                valid=diff_op_t[i]>0
                use=(genem_norm[i,:]!=1)
                power=np.power(diff_op_t[i,valid,None],genem_norm[i,use][None,:])
                data_imputed_g[i,use]=np.einsum("ij,ij->j",power,normalize_data[np.ix_(valid,use)])/power.sum(axis=0)
"""+s[j:]
  exec(s,module.__dict__)
  return module.AcImpute().fit_transform(a.T).T
 if m=='Sanqi_CGCG':
  cells=json.load(open('../myq22/Sanqi_CGCG.ipynb'))['cells']
  s='\n'.join(''.join(cells[i]['source']) for i in [1,3,5,7])
  s=s.replace('threads(3)','threads(1)').replace('limits=3','limits=1').replace('or (raw != np.floor(raw)).any() or (raw != raw.astype(np.float32)).any()','')
  ns={}
  exec(s,ns)
  with tempfile.TemporaryDirectory(dir='.') as t:
   v=np.load(ns['train'](f,Path(t)/'run',seed=42))['prediction'].T.astype(float)
   v[x>0]=x[x>0]
   return v
 if m=='CDSImpute':
  from scipy.spatial.distance import cdist
  from scipy.stats import rankdata
  # CDSAlgorithm's internal getPreprocessedData
  z=np.log2(1+x)
  g=(x==0).sum(1)>10
  z=z[g]
  u,s,_=np.linalg.svd(z.T-z.T.mean(0),full_matrices=False)
  l=u[:,:2]*s[:2]
  dist=cdist(l,l);np.fill_diagonal(dist,np.inf)
  near=dist.min(1);sr=np.sort(near);k=len(sr)//4
  keep=near<=sr[-k-1]+1.5*(sr[-k-1]-sr[k-1])
  z=z[:,keep]
  def top(m):return m>np.nanquantile(m,.95,axis=0)
  nb=(top(np.corrcoef(z.T))&top(np.corrcoef(rankdata(z,axis=0).T)))|top(-cdist(z.T,z.T))
  for j in range(z.shape[1]):
   group=z[:,nb[:,j]]
   n=(group>1).sum(1)
   use=(z[:,j]==0)&(n>.005*group.shape[1])
   z[use,j]=np.where(group>1,group,0).sum(1)[use]/n[use]
  out=x.copy();out[np.ix_(g,keep)]=np.exp2(z)-1
  return out
 raise ValueError(m)
