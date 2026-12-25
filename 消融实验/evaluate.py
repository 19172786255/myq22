from pathlib import Path
import numpy as np
import pandas as pd
import hashlib
data=Path('../myq22/data')
if not data.exists():data=Path('../data')
xf=pd.read_csv(next(data.glob('*dropout*.csv')),index_col=0)
yf=pd.read_csv(data/'true_data.csv',index_col=0)
assert yf.index.is_unique and yf.columns.is_unique
y=yf.loc[xf.index,xf.columns].to_numpy(dtype=float)
x=xf.to_numpy(dtype=float)
assert x.shape==y.shape==(2000,3005) and np.isfinite(y).all() and y.min()>=0
obs=x>0
assert np.array_equal(x[obs],y[obs])
regions=dict(all=np.ones_like(obs),dropped=~obs&(y>0),true_zero=~obs&(y==0),observed=obs)
rows=[]
def score(name,seed,v):
    assert np.isfinite(v).all() and v.min()>=0 and np.array_equal(x[obs],v[obs])
    for region,mask in regions.items():
        a,b=v[mask].astype(float),y[mask]
        err=a-b
        pcc=np.corrcoef(a,b)[0,1] if a.std() and b.std() else np.nan
        rows.append(dict(model=name,seed=seed,region=region,n=len(a),PCC=pcc,L1=abs(err).mean(),RMSE=np.sqrt((err**2).mean()),positive_rate=(a>.5).mean(),imputed_ratio=(v[~obs]>.5).mean()))
score('A0',0,x)
for f in sorted(Path('matrices').glob('*_[1-5].npz')):
    name,s=f.stem.split('_')
    with np.load(f) as z:
        assert np.array_equal(z['genes'],xf.index.to_numpy(str)) and np.array_equal(z['cells'],xf.columns.to_numpy(str))
        score(name,int(s),z['prediction'])
df=pd.DataFrame(rows)
summary=[]
for name,g in df.groupby('model'):
    d={'model':name,'runs':g.seed.nunique()}
    for region,b in g.groupby('region',sort=False):
        for metric in ['PCC','L1','RMSE','positive_rate']:
            h=b[metric]
            key={'dropped':'Recall','true_zero':'FPR0'}.get(region) if metric=='positive_rate' else metric+'_'+region
            if key:d[key]=(f'{h.mean():.6f} ± {h.std():.6f}' if len(h)>1 else f'{h.mean():.6f}') if h.notna().any() else 'NA'
    h=g[g.region=='all'].imputed_ratio
    d['imputed_ratio']=f'{h.mean():.6f} ± {h.std():.6f}' if len(h)>1 else f'{h.mean():.6f}'
    summary.append(d)
table=pd.DataFrame(summary)
df.to_csv('metrics.csv',index=False,na_rep='NA')
table.to_csv('summary.csv',index=False,encoding='utf-8-sig')
with pd.ExcelWriter('Zeisel.xlsx',engine='openpyxl') as w:
    for title,frame in [('汇总',table),('逐种子',df)]:
        frame.to_excel(w,sheet_name=title,index=False,na_rep='NA')
        ws=w.sheets[title]
        ws.freeze_panes='C2'
        ws.auto_filter.ref=ws.dimensions
        for col in ws.columns:ws.column_dimensions[col[0].column_letter].width=26
print(table.iloc[:,:8].to_string(index=False))
