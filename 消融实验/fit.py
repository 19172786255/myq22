from model import *
root=Path('cache')/f'{mode}_{seed}.ckpt'
model,x,groups,r,genes,cells=train(DATA,None,seed=seed)
torch.save((model.state_dict(),r),root.with_suffix('.part'))
root.with_suffix('.part').replace(root)
