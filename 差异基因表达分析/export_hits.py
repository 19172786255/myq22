"""Export every significant hit in a spreadsheet-readable format."""
from de import *
for n in names:
    g=info(n)[0]
    contrasts_here=contrasts(n)
    for rate in (0,10,20,30,40):
        hits=[]
        count=0
        for t in tasks(n):
            if t[2]!=rate:continue
            with np.load(path(t),allow_pickle=False) as a:
                i,j=np.nonzero(a['DE'])
                count+=len(i)
                fc=a['log2FC'][i,j]
                hits.append(pd.DataFrame({'方法':t[1],'参考组A':a['contrasts'][i,0],'目标组B':a['contrasts'][i,1],'基因':g[j],
                    '方向':np.where(fc>0,'B高','A高'),'log2FC':fc,'P值':a['pvalue'][i,j],'FDR':a['FDR'][i,j]}))
        tab=pd.concat(hits,ignore_index=True)
        assert len(tab)==count and count<1048576
        d=out/'显著基因清单'/n
        d.mkdir(parents=True,exist_ok=True)
        f=d/('True.csv.gz' if not rate else f'{rate}%.csv.gz')
        tab.to_csv(f,index=False,encoding='utf-8-sig',compression={'method':'gzip','compresslevel':3})
        print(n,rate,count,flush=True)
