"""Verify the clustering output, then generate the comparison workbook."""
from cluster import labels,tasks,output
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score,silhouette_score
from sklearn.metrics.cluster import pair_confusion_matrix
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,Alignment,PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.formatting.rule import ColorScaleRule

names=['Dataset1','Mixture','NB','ZINB','Klein','Kolodziejczyk','Time','Type','Zeisel']
fields=['ARI','JI','NMI','PS','ASW']
abbr=['调整兰德指数','细胞对 Jaccard 指数','归一化互信息','纯度','平均轮廓系数']
rates=[10,20,30,40]
records=[]
for t in tasks():
    n,m,p,f,h=t
    cells,genes,y=labels(n)
    with np.load(output(t),allow_pickle=False) as a:
        z=a['umap']
        pred=a['cluster']
        val=a['scores']
        assert np.array_equal(a['cells'],cells) and np.array_equal(a['y'],y)
        assert z.shape==(len(cells),2) and np.isfinite(z).all()
        assert len(np.unique(pred))==len(np.unique(y))
        assert h is None or a['sha256'].item()==h
    tn,fp,fn,tp=pair_confusion_matrix(y,pred).ravel()
    purity=sum(np.bincount(y[pred==j]).max() for j in np.unique(pred))/len(y)
    independent=[adjusted_rand_score(y,pred),tp/(tp+fp+fn),normalized_mutual_info_score(y,pred),purity,silhouette_score(z,y)]
    assert np.allclose(independent,val,atol=1e-8,rtol=1e-7),t
    records.append([n,'模拟' if n in names[:4] else '实验',m,p/100,len(cells),len(genes),len(np.unique(y)),*val,str(output(t))])
cols=['数据集','类型','方法','遮蔽率','细胞数','基因数','类别数 K']+fields+['结果文件']
df=pd.DataFrame(records,columns=cols)
assert len(df)==585 and not df.duplicated(['数据集','方法','遮蔽率']).any()
assert df.groupby('数据集').size().eq(65).all()
assert len(list(Path('聚类结果').glob('*/*.npz')))==585
df.to_csv('聚类指标明细.csv',index=False,encoding='utf-8-sig')
lookup={(r[0],r[2],round(100*r[3])):r[7:12] for r in records}
methods=['Dropout','Sanqi_CGCG']+sorted(set(df['方法'])-{'True','Dropout','Sanqi_CGCG'})
assert len(methods)==16
w=Workbook()
w.remove(w.active)
navy='16334F'
teal='086863'
ink='17314A'
def sheet(title,widths,freeze):
    s=w.create_sheet(title)
    s.sheet_view.showGridLines=False
    s.freeze_panes=freeze
    s.sheet_properties.pageSetUpPr.fitToPage=True
    s.page_setup.fitToWidth=1
    s.page_setup.fitToHeight=1 if title!='全部明细' else 0
    s.page_setup.orientation='landscape'
    s.page_setup.paperSize=s.PAPERSIZE_A3
    s.sheet_properties.tabColor=teal if title in ['Sanqi_CGCG','全部明细'] else navy
    s.sheet_format.defaultRowHeight=20
    for i,v in enumerate(widths,1):s.column_dimensions[get_column_letter(i)].width=v
    return s
def put(s,i,j,v,bg='FFFFFF',fg=ink,bold=False,left=False,fmt=None):
    c=s.cell(i,j,v)
    c.fill=PatternFill('solid',fgColor=bg)
    c.font=Font(name='Calibri',size=11,bold=bold,color=fg)
    c.alignment=Alignment(horizontal='left' if left else 'center',vertical='center',indent=int(left))
    if fmt:c.number_format=fmt
    return c
def bar(s,i,a,b,title,bg=navy,fg='FFFFFF'):
    s.merge_cells(start_row=i,end_row=i,start_column=a,end_column=b)
    put(s,i,a,title,bg,fg,True,True)
    s.row_dimensions[i].height=26
def header(s,i,values):
    for j,v in enumerate(values,1):put(s,i,j,v,teal,'FFFFFF',True)
    s.row_dimensions[i].height=23
s=sheet('说明',[22,26,20,20,20,20,20],None)
bar(s,1,1,7,'单细胞聚类评估    /    GDCC 下游流程    ·    9 个数据集    ·    585 份矩阵')
for i,line in enumerate([
'每组含 1 份真值、4 份未插补遮蔽输入和 60 份插补结果。True 只计算一次。Dropout 表示未插补输入。',
'全部明细提供原始得分与结果路径。Sanqi_CGCG 工作表比较真值、遮蔽输入和本方法。各数据集工作表横向比较四档遮蔽率。',
'每个细胞归一化到 10,000 后做 log1p。直接用表达矩阵建 5 近邻图，二维 UMAP 后做 K-means。类别数取自标签。',
'五项指标均越大越好。ASW 使用参考标签而非预测簇。分数显示三位小数，单元格保留计算精度。',
'模拟数据集为 Dataset1、Mixture、NB、ZINB。Time 的参考标签为采样时间，不能直接解释为细胞类型。',
'各组使用一次固定种子评估，未训练 GDCC。SAVER-null 采用均值先验，DrImpute 使用 nstart=10。'],3):
    bar(s,i,1,7,line,'EFF5F8' if i%2 else 'E0F1EE',ink)
for i,(f,label,desc) in enumerate(zip(fields,abbr,['按细胞对衡量分区一致性，校正随机一致性。','同时属于同类且同簇的细胞对数除以同类或同簇的细胞对数。','参考类别与预测簇的互信息，按两者熵的算术平均归一化。','每个预测簇内人数最多的参考类别计数之和除以总细胞数。','在二维 UMAP 上按参考标签计算平均轮廓系数，可为负值。']),10):
    put(s,i,1,f,teal,'FFFFFF',True)
    put(s,i,2,label,'DCEBF4',ink,True)
    bar(s,i,3,7,desc,'EFF5F8',ink)
header(s,16,['数据集','类型','细胞数','基因数','类别数 K','矩阵数','打开分表'])
for i,n in enumerate(names,17):
    r=df[df['数据集']==n].iloc[0]
    for j,v in enumerate([n,r.iloc[1],*r.iloc[4:7],65,'查看'],1):
        c=put(s,i,j,v,'F0F5FA' if i%2 else 'FFFFFF',teal if j==7 else ink,j==7)
        if j==7:c.hyperlink=f"#'{n}'!A1"
s=sheet('全部明细',[20,11,21,12,12,12,12]+[12]*5+[54],'E2')
header(s,1,cols)
for i,r in enumerate(records,2):
    for j,v in enumerate(r,1):
        bg={'True':'DCEAFB','Dropout':'FCECD3','Sanqi_CGCG':'D3F1E8'}.get(r[2],'F3F7FA' if i%2 else 'FFFFFF')
        put(s,i,j,v,bg,ink,r[2]=='Sanqi_CGCG',j in (1,3,13),'0%' if j==4 else '0.000' if 8<=j<=12 else None)
s.auto_filter.ref=f'A1:M{len(records)+1}'
s.print_title_rows='1:1'
s=sheet('Sanqi_CGCG',[20,12]+[12]*15,'C4')
bar(s,1,1,17,'Sanqi_CGCG    /    同一遮蔽率下的输入、插补与真值对照    ·    真值在四行重复展示')
for j,label in enumerate(['Dropout  ·  遮蔽输入','Sanqi_CGCG  ·  插补后','True  ·  真值参考']):
    bar(s,2,3+5*j,7+5*j,label,teal if j==1 else '325D80')
header(s,3,['数据集','遮蔽率']+fields*3)
for k,n in enumerate(names):
    for b,p in enumerate(rates):
        i=4+k*4+b
        for j,v in enumerate([n,p/100,*lookup[n,'Dropout',p],*lookup[n,'Sanqi_CGCG',p],*lookup[n,'True',0]],1):
            put(s,i,j,v,('D6F1E7' if k%2 else 'E9F8F3') if 8<=j<=12 else ('EAF0F6' if k%2 else 'FFFFFF'),ink,8<=j<=12,j==1,'0%' if j==2 else '0.000' if j>2 else None)
s.auto_filter.ref='A3:Q39'
for n in names:
    s=sheet(n,[21]+[11]*20,'B5')
    s.sheet_view.zoomScale=80
    bar(s,1,1,21,n+'    /    五项聚类指标    ·    四档随机遮蔽')
    bar(s,2,1,21,'True 为未遮蔽真值，仅计算一次并在四档重复展示。Dropout 为对应未插补输入。比较同一档、同一列的数值。','E4F1F5',ink)
    for j,p in enumerate(rates):bar(s,3,2+5*j,6+5*j,str(p)+'% 遮蔽',teal if j%2 else '315B7D')
    header(s,4,['方法']+fields*4)
    for i,m in enumerate(['True']+methods,5):
        bg={'True':'DCEAFB','Dropout':'FCECD3','Sanqi_CGCG':'D3F1E8'}.get(m,'F0F5FA' if i%2 else 'FFFFFF')
        put(s,i,1,m,bg,ink,True,True)
        for j,p in enumerate(rates):
            for k,v in enumerate(lookup[n,m,p if m!='True' else 0]):
                put(s,i,2+5*j+k,v,bg,ink,m=='Sanqi_CGCG',fmt='0.000')
    s.auto_filter.ref='A4:U21'
out=Path('聚类指标汇总.xlsx')
w.save(out)
w=load_workbook(out,data_only=True)
assert len(w.sheetnames)==12
for n in names:
    for i,m in enumerate(['True']+methods,5):
        for j,p in enumerate(rates):
            np.testing.assert_allclose([w[n].cell(i,2+5*j+k).value for k in range(5)],lookup[n,m,p if m!='True' else 0],atol=1e-13)
for i,r in enumerate(records,2):
    np.testing.assert_allclose([w['全部明细'].cell(i,j).value for j in range(8,13)],r[7:12],atol=1e-13)
for i,row in enumerate(w['Sanqi_CGCG'].iter_rows(min_row=4,values_only=True)):
    n,p=row[:2]
    for j,m in enumerate(['Dropout','Sanqi_CGCG','True']):
        np.testing.assert_allclose(row[2+5*j:7+5*j],lookup[n,m,round(p*100) if j<2 else 0],atol=1e-13)
print('Verified',len(df),'matrices and',len(df)*5,'scores')
