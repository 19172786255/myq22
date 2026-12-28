from pathlib import Path
import sys,hashlib
import pandas as pd,numpy as np
root=Path('../myq22/数据恢复')
sys.path.insert(0,str(root))
from evaluate import metrics,book
path=root/'指标明细.csv'
df=pd.read_csv(path,float_precision='round_trip')
assert len(df)==576 and not df.duplicated(['数据集','方法','遮蔽率']).any()
changed=set(df.loc[df.状态=='待确认来源','数据集'])
df.loc[df.状态=='待确认来源','状态']='尚未完成'
for i,row in df.iterrows():
 name,m,p=row.iloc[:3]
 if row.iloc[3]=='已完成':continue
 file=Path('pred')/f'{m}_{name}_{p[:-1]}.npy'
 if not file.exists():continue
 v=np.load(file)
 a=pd.read_csv(root/name/('dropout'+p[:-1]+'.csv'),index_col=0)
 y=pd.read_csv(root/name/'true_data.csv',index_col=0)
 assert a.index.equals(y.index) and a.columns.equals(y.columns) and v.shape==y.shape and np.isfinite(v).all()
 x=a.values
 df.iloc[i,3:]=['已完成']+metrics(np.where(x>0,x,np.maximum(v,0)),y.values)+metrics(v,y.values)+[hashlib.sha256(v.tobytes()).hexdigest(),int((v<0).sum())]
 changed.add(name)
 print('完成',m,name,p)
for name in sorted(changed):
 book(root/name/'指标.xlsx',df[df['数据集']==name])
if changed:
 book(root/'全部指标.xlsx',df)
 df.to_csv(path,index=False,encoding='utf-8-sig')
 for name in changed|{None}:
  f=root/name/'指标.xlsx' if name else root/'全部指标.xlsx'
  z=pd.read_excel(f,sheet_name='方法输出')
  d=df[df['数据集']==name] if name else df
  assert len(z)==len(d) and np.allclose(z[['PCC','RMSE','L1']],d[['native_PCC','native_RMSE','native_L1']],equal_nan=True)
print('total',sum((df.状态=='已完成')&(df.方法!='Input')))
