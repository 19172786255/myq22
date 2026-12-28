import sys,os,tempfile,subprocess
from pathlib import Path
import numpy as np,pandas as pd
def ag(a):
 code=Path('AGImpute/AGImpute.py').read_text().replace('from torchvision import transforms','import types\ntransforms=types.SimpleNamespace(Compose=lambda steps:steps[0])')
 code=code.replace('opt = parser.parse_args()','opt = parser.parse_args()\ntorch.manual_seed(42)\nnp.random.seed(42)')
 cut=code.rindex('        for i in dropoutevent:')
 end=code.index('        impute_data = li_data',cut)
 code=code[:cut]+"""        hits = np.zeros(data.shape,dtype=bool)
        if len(dropoutevent):
            rows,cols=np.asarray(dropoutevent,dtype=int).T
            hits[rows,cols]=True
        hits &= np.isin(np.arange(data.shape[1]),feature_gene)[None,:]
        for label in np.unique(clu_label_ar):
            mask=clu_label_ar==label
            hits[mask] &= (data.values[mask]==0).mean(axis=0)<.95
        li_data=li_data.mask(hits,out_result.reindex_like(li_data))
"""+code[end:]
 with tempfile.TemporaryDirectory(dir='.') as t:
  a.T.to_csv(t+'/input.csv')
  from ag_fast import optimized_source
  Path(t,'StatisticalLearningModule.py').write_text(optimized_source())
  Path(t,'agrun.py').write_text(code)
  env=dict(os.environ,PYTHONPATH=str(Path('AGImpute').resolve()))
  subprocess.run([sys.executable,'-u',t+'/agrun.py','--file_c',t+'/','--file_model',t+'/','--outdir',t,'--name','input','--img_size','8','--epochs_g','10','--batch_size','4','--feature_gene_num',str(len(a))],env=env,check=True)
  z=pd.read_csv(t+'/result/agimpute_input.csv',index_col=0)
  assert list(z.index)==list(a.columns) and list(z.columns)==list(a.index)
  return np.expm1(z.values.T)*a.values.sum(0)/10000
