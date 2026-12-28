import torch,sys,numpy as np,random,os
from pathlib import Path
sys.path.insert(0,'Imputation-for-scRNA-seq-main/src')
from CLIMP import CLImputeUtils as u
def run(name,p):
 dest=Path('pred')/f'CL-Impute_{name}_{p}.npy'
 if dest.exists() or (Path("../myq22/数据恢复")/name/"插补矩阵"/f"{p}%"/"CL-Impute.npz").exists():return
 print('START',name,p,flush=True)
 random.seed(42);torch.manual_seed(42);np.random.seed(42)
 data,cells,genes=u.load_data(Path('../myq22/数据恢复')/name/f'dropout{p}.csv')
 X=torch.FloatTensor(data.copy())
 net=u.training(X,hidden_size=128,epoch=100,aug_rate=.4)
 net.eval()
 with torch.no_grad():
  z=net(X)
  assert torch.isfinite(z).all()
  sim=torch.cat([torch.cosine_similarity(q[:,None],z[None,:],dim=-1) for q in z.split(64)])
  chosen=sim.fill_diagonal_(0).argsort()[:,-20:].numpy()
  if len(data)<=500:assert np.array_equal(chosen,u.select_neighbours(net,X,20))
  v=u.LS_imputation(data,chosen,X.device,filter_noise=2).T.astype(float)
  assert v.shape==data.T.shape and np.isfinite(v).all()
  np.save(dest.with_suffix('.tmp.npy'),v)
  dest.with_suffix('.tmp.npy').replace(dest)
  print('DONE',name,p,flush=True)
if __name__=='__main__':
 for n in sys.argv[1:]:
  for p in [10,20,30,40]:run(n,p)
