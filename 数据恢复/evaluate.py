from pathlib import Path
import numpy as np,pandas as pd,hashlib,json
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
methods='AcImpute AGImpute CL-Impute CDSImpute AutoClass GE-Impute DeepImpute scImpute CCI MAGIC FRMC I-Impute kNN-smoothing scDDI Sanqi_CGCG'.split()
def metrics(x,y):
 a=x.ravel().astype(float);b=y.ravel().astype(float)
 assert a.shape==b.shape and np.isfinite(a).all() and a.std()>0
 diff=a-b
 return [float(np.corrcoef(a,b)[0,1]),np.sqrt((diff**2).mean()),np.abs(diff).mean()]
def book(f,df):
 cols=['PCC','RMSE','L1']
 frames={}
 for mode,label in [('fill','统一保留非零'),('native','方法输出')]:
  d=df[['数据集','方法','遮蔽率','状态']+[mode+'_'+c for c in cols]].copy()
  d.columns=['数据集','方法','遮蔽率','状态']+cols
  frames[label]=d
 frames['核验']=df[['数据集','方法','遮蔽率','预测SHA256','非零值保留前的负数个数']]
 with pd.ExcelWriter(f,engine='openpyxl') as w:
  for title,t in frames.items():
   t.to_excel(w,index=False,sheet_name=title)
   ws=w.sheets[title];ws.freeze_panes='E2';ws.auto_filter.ref=ws.dimensions
   for i in range(1,ws.max_column+1):
    ws.column_dimensions[get_column_letter(i)].width=70 if i==4 and title=='核验' else 22
   for cell in ws[1]:
    cell.fill=PatternFill('solid',fgColor='143958');cell.font=Font(color='FFFFFF',bold=True)
   for row in ws.iter_rows(min_row=2):
    for cell in row:
     if row[1].value=='Sanqi_CGCG':cell.fill=PatternFill('solid',fgColor='C8F2EB')
     if isinstance(cell.value,float):cell.number_format='0.000000'
def main():
 cache=Path('scores.json')
 data=json.loads(cache.read_text()) if cache.exists() else {}
 allrows=[]
 for folder in sorted(Path('out').iterdir()):
  if not folder.is_dir():continue
  name=folder.name;rows=[]
  y=pd.read_csv(folder/'true_data.csv',index_col=0).values.astype(float)
  for p in ('10','20','30','40'):
   x=pd.read_csv(folder/f'dropout{p}.csv',index_col=0).values.astype(float)
   for m in ['Input']+methods:
    path=Path('pred')/name/p/(m+'.npy')
    key=str(path)
    found=m=='Input' or path.is_file()
    info=[name,m,p+'%']
    if not found:
     rows.append(info+['待确认来源' if m=='CL-Impute' else '尚未完成']+[None]*8)
     continue
    stamp=path.stat().st_mtime_ns if m!='Input' else 0
    if data.get(key,[None])[0]!=stamp:
     v=np.load(path) if m!='Input' else x.copy()
     assert v.shape==y.shape
     neg=int((v<0).sum())
     h=hashlib.sha256(v.tobytes()).hexdigest()
     native=metrics(v,y)
     filled=metrics(np.where(x>0,x,np.maximum(v,0)),y)
     data[key]=[stamp]+filled+native+[h,neg]
    rows.append(info+['已完成']+data[key][1:])
   cache.write_text(json.dumps(data))
  df=pd.DataFrame(rows,columns=['数据集','方法','遮蔽率','状态','fill_PCC','fill_RMSE','fill_L1','native_PCC','native_RMSE','native_L1','预测SHA256','非零值保留前的负数个数'])
  book(folder/'指标.xlsx',df)
  allrows.append(df)
 df=pd.concat(allrows)
 df.to_csv('out/指标明细.csv',index=False,encoding='utf-8-sig')
 book('out/全部指标.xlsx',df)
 print(df[df['状态']=='已完成'].groupby('方法').size())
if __name__=='__main__':main()
