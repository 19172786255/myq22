from de import *
def control(t):
    n,m,p=t
    g,c,y=info(n)
    classes,counts=np.unique(y,return_counts=True)
    a=classes[counts.argmax()]
    ids=np.random.default_rng(42).permutation(np.flatnonzero(y==a))
    split=len(ids)//2
    x=read(*t)[:,ids]
    a1=x[:,:split]
    a2=x[:,split:]
    pv=mannwhitneyu(np.log1p(a1),np.log1p(a2),axis=1,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue
    q=false_discovery_control(pv,method='bh')
    lfc=np.log2((1+a2.mean(1))/(1+a1.mean(1)))
    hit=(q<.05)&(abs(lfc)>=.5)
    return [n,m,str(p)+'%',a,split,len(ids)-split,len(g),int((pv<.05).sum()),int((q<.05).sum()),int(hit.sum()),hit.mean()]
if __name__=='__main__':
    table=pd.DataFrame([control(t) for n in names for t in tasks(n)],columns=['数据集','方法','遮蔽率','参考类','A细胞数','B细胞数','基因数','P小于0.05','FDR小于0.05','双阈值检出数','双阈值检出比例'])
    assert len(table)==585 and table.notna().all().all()
    table.to_csv(out/'同类随机分组.csv',index=False,encoding='utf-8-sig')
    print(table.groupby('方法')['双阈值检出数'].sum())
