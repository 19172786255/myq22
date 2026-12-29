"""Multi-group test with the original simulation factors as reference."""
from summary import *
from scipy.stats import rankdata,chi2,kruskal
def kw(x,y):
    groups=np.unique(y)
    n=x.shape[1]
    ranks=rankdata(x,axis=1)
    # Between-group rank sum of squares divided by the tie-corrected variance.
    ss=sum((ranks[:,y==k].mean(1)-(n+1)/2)**2*(y==k).sum() for k in groups)
    var=ranks.var(axis=1,ddof=1)
    H=np.divide(ss,var,out=np.zeros_like(ss),where=var>0)
    return chi2.sf(H,len(groups)-1)
def analyze():
    frames=[]
    folder=out/'模拟多组检验'
    folder.mkdir(exist_ok=True)
    for n in ['Mixture','NB','ZINB']:
        genes,_,y=info(n)
        factors=pd.read_csv(out/'模拟因子'/f'{n}.csv',index_col=0).filter(regex='^DEFacGroup')
        assert np.array_equal(genes,factors.index) and factors.shape==(len(genes),5)
        truth=np.ptp(factors.to_numpy(),axis=1)>0
        detail=[]
        for t in tasks(n):
            _,m,p=t
            x=np.log1p(read(*t))
            pv=kw(x,y)
            if m in ('True','Sanqi_CGCG'):
                for row,pr in zip(x[::40],pv[::40]):
                    if np.ptp(row)>0:
                        assert np.isclose(kruskal(*(row[y==v] for v in np.unique(y))).pvalue,pr,atol=1e-11)
            q=false_discovery_control(pv)
            called=q<.05
            tp=(called&truth).sum()
            fp=(called&~truth).sum()
            tn=(~called&~truth).sum()
            fn=(~called&truth).sum()
            score=-pv
            frames.append([n,m,f'{p}%',len(genes),truth.sum(),called.sum(),tp,fp,tn,fn,ratio(tp,tp+fp),ratio(tp,tp+fn),ratio(2*tp,2*tp+fp+fn),ratio(fp,fp+tn),ratio(fp,fp+tp),roc_auc_score(truth,score),average_precision_score(truth,score)])
            detail.append(pd.DataFrame({'方法':m,'遮蔽率':f'{p}%','基因':genes,'模拟差异':truth,'P值':pv,'FDR':q,'检出':called}))
        pd.concat(detail).to_csv(folder/f'{n}.csv.gz',index=False,encoding='utf-8-sig')
        print(n,flush=True)
    df=pd.DataFrame(frames,columns=['数据集','方法','遮蔽率','基因数','模拟差异数','检出数','TP','FP','TN','FN','Precision','Recall','F1','FPR','FDP','AUROC','AP'])
    assert len(df)==195
    df.to_csv(out/'模拟多组检验.csv',index=False,encoding='utf-8-sig')
if __name__=='__main__':analyze()
