from pathlib import Path
import numpy as np,pandas as pd,hashlib,sys,os
base=Path('../myq22/数据恢复')
sys.path.insert(0,str(base))
from evaluate import metrics
def digest(v):return hashlib.sha256(v if isinstance(v,bytes) else v.tobytes()).hexdigest()
def book(df,file):
 tmp=file.with_suffix('.tmp.xlsx')
 with pd.ExcelWriter(tmp,engine='openpyxl') as w:
  for title,cols in [('直接输入',list(df.columns[:7])),('文件核验',list(df.columns[:4])+list(df.columns[7:]))]:
   table=df[cols].copy()
   if title=='直接输入':
    table['替换方法配置']=table['方法'].map({'SAVER-null':'null.model=TRUE','ALRA':'自动选秩, q=10','DrImpute':'nstart=10, k=10–15'}).fillna('')
   table.to_excel(w,sheet_name=title,index=False)
   s=w.sheets[title];s.freeze_panes='D2';s.auto_filter.ref=s.dimensions
   for i,c in enumerate(s.columns):
    s.column_dimensions[c[0].column_letter].width=72 if i>=4 and title=='文件核验' else 20
    if i>=4 and title=='直接输入':
     for cell in c[1:]:cell.number_format='0.000000'
 check=pd.read_excel(tmp)
 assert len(check)==len(df) and np.allclose(check.iloc[:,4:7].values.astype(float),df.iloc[:,4:7].values.astype(float),equal_nan=True)
 tmp.replace(file)
path=base/'矩阵清单.csv'
if path.exists(): df=pd.read_csv(path,float_precision='round_trip',keep_default_na=False,na_values=[''])
else:
 df=pd.read_csv(base/'指标明细.csv').query('方法!="Input"').iloc[:,:3].reset_index(drop=True)
 df['状态']='待归档'
 for k in ('PCC','RMSE','L1'):df[k]=np.nan
 for k in ('路径','输入SHA256','预测SHA256'):df[k]=''
assert len(df)==540 and not df.duplicated(['数据集','方法','遮蔽率']).any()
changes=set()
for old,new in [('AGImpute','ALRA'),('scDDI','DrImpute'),('scImpute','SAVER-null')]:
 mask=df['方法'].eq(old)
 if mask.any():
  assert mask.sum()==36 and df.loc[mask,'状态'].eq('待归档').all() and not df['方法'].eq(new).any()
  changes.update(df.loc[mask,'数据集'])
  df.loc[mask,'方法']=new
assert df.groupby('方法').size().eq(36).all() and df['方法'].nunique()==15
if path.exists():
 from openpyxl import load_workbook
 summary=base/'直接输入汇总.xlsx'
 if summary.exists():
  wb=load_workbook(summary,read_only=True)
  if wb.worksheets[0]['H1'].value!='替换方法配置': changes.update(df['数据集'])
  wb.close()
batch_bytes=0
last_name=None
last_input=None
for i,row in df.iterrows():
 name,m,p=row.iloc[:3]
 dest=base/name/'插补矩阵'/p/(m+'.npz')
 if row.状态=='已归档':
  assert dest.exists()
  continue
 f=Path('pred')/f'{m}_{name}_{p[:-1]}.npy'
 if not f.exists():continue
 inp=base/name/f'dropout{p[:-1]}.csv'
 if last_name!=name:
  y=pd.read_csv(base/name/'true_data.csv',index_col=0)
  last_name=name
 if inp!=last_input:
  a=pd.read_csv(inp,index_col=0)
  in_hash=digest(inp.read_bytes())
  last_input=inp
 v=np.load(f,allow_pickle=False)
 assert y.index.equals(a.index) and y.columns.equals(a.columns) and v.shape==a.shape and np.isfinite(v).all()
 dest.parent.mkdir(parents=True,exist_ok=True)
 tmp=dest.with_suffix('.tmp.npz')
 np.savez_compressed(tmp,prediction=v,genes=a.index.to_numpy(str),cells=a.columns.to_numpy(str))
 with np.load(tmp,allow_pickle=False) as z:
  assert np.array_equal(z['genes'],a.index.to_numpy(str)) and np.array_equal(z['cells'],a.columns.to_numpy(str))
  assert np.array_equal(v,z['prediction'])
  score=metrics(z['prediction'],y.values)
 tmp.replace(dest)
 df.iloc[i,3:]=['已归档']+score+[str(dest.relative_to(base)),in_hash,digest(v)]
 changes.add(name)
 print(name,p,m,score,flush=True)
 batch_bytes+=dest.stat().st_size
 if batch_bytes>=100*1024**2:break
if changes or not path.exists():
 for name,g in df.groupby('数据集'):
  if name in changes or not path.exists():book(g,base/name/'直接输入指标.xlsx')
 book(df,base/'直接输入汇总.xlsx')
 df.to_csv(path.with_suffix('.tmp'),index=False,encoding='utf-8-sig')
 path.with_suffix('.tmp').replace(path)
print('archived',sum(df.状态=='已归档'))
