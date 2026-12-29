"""Recheck selected gene statistics for all 585 matrices and verify exported hit lists."""
from de import *
from scipy.stats import ranksums
from scipy.special import ndtr
from scipy.stats import tiecorrect,rankdata
import csv,gzip
def validate(n):
    g,c,y=info(n)
    totals={}
    for t in tasks(n):
        x=read(*t)
        with np.load(path(t)) as file:
            fc,pv,q,hit=(file[k] for k in ['log2FC','pvalue','FDR','DE'])
            totals[t[2],t[1]]=int(hit.sum())
            for i,(a,b) in enumerate(contrasts(n)):
                ix=(37*i+17*t[2]+50)%len(g)
                s=x[ix,y==a];v=x[ix,y==b]
                assert np.isclose(np.log2((v.mean()+1)/(s.mean()+1)),fc[i,ix])
                n1,n2=len(s),len(v)
                ranks=rankdata(np.log1p(np.r_[s,v]))
                u=ranks[:n1].sum()-n1*(n1+1)/2
                se=np.sqrt(n1*n2*(n1+n2+1)*tiecorrect(ranks)/12)
                p=1 if not se else min(1,2*ndtr((.5-abs(u-n1*n2/2))/se))
                assert abs(p-pv[i,ix])<1e-9,(t,i,p,pv[i,ix])
    from collections import Counter
    for r in [0,10,20,30,40]:
        f=out/'显著基因清单'/n/('True.csv.gz' if r==0 else str(r)+'%.csv.gz')
        with gzip.open(f,'rt',encoding='utf-8-sig') as h:
            gen=csv.reader(h)
            next(gen)
            counts=Counter(row[0] for row in gen)
        assert all(counts[m]==totals[p,m] for p,m in totals if p==r)
    print(n,'OK',flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:list(pool.map(validate,names))
