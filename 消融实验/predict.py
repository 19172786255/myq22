from model import *
state,r=torch.load(f'cache/{mode}_{seed}.ckpt')
count,genes,cells=read_counts(DATA)
x=torch.from_numpy(count)
groups=build_groups(x,6,seed)
import model as module
module.values={int(g[0][0]):x[:,g[0]].contiguous() for g in groups}
net=Sanqi(x,r)
net.load_state_dict(state)
net.eval()
sigma,energy=moments(x)
outputs={k:count.copy() for k in (['A7','A6','Residual'] if mode=='A7' else [mode])}
def save(k,v):
    outputs[k][:,target]=torch.where(y>0,y,v).numpy()
def basic(p,m):
    return (1-r)*p/(1-r*p)*m
with torch.no_grad():
    for group in groups:
        target,_,_,_,n,e,_=group
        y=x[:,target]
        batches=[net(x,group,rows) for rows in torch.arange(len(x)).split(192)]
        m=torch.cat([b[1].exp() for b in batches])
        if mode=='A5':
            save(mode,m)
            continue
        p=torch.cat([b[0] for b in batches])
        if mode=='A7':save('A6',basic(p,m))
        if mode!='A1':
            d=(y>0).float()
            def mix(v):
                return torch.cat([(e[i,:,None]*v[n[i]]).sum(1) for i in torch.arange(len(x)).split(192)])
            p=(p+.32*mix(d-r*p)).clamp(.001,.999)
            shift=mix((y-m)*d)/(mix(d)+.20)
            m=m+.40*torch.clamp(shift,-.55*m,.55*m)
        if mode=='A7':save('Residual',basic(p,m))
        save(mode,calibrated_estimate(p,m.log(),r,net.frequency[target],sigma[target],energy[target]))
for k,v in outputs.items():
    assert np.isfinite(v).all() and v.min()>=0 and np.array_equal(v[count>0],count[count>0])
    path=Path(f'matrices/{k}_{seed}.npz')
    tmp=path.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,prediction=v.T.copy(),genes=genes,cells=cells)
    tmp.replace(path)
    print(path)
