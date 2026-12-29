from summary import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import TwoSlopeNorm
def heat(ax,d,names,methods,metric,title,low=0,high=1):
    table=d.pivot(index='方法',columns='数据集',values=metric).loc[methods,names]
    a=table.values
    img=ax.imshow(a,aspect='auto',vmin=low,vmax=high,cmap='YlGnBu')
    for i,row in enumerate(a):
        for j,x in enumerate(row):
            if np.isfinite(x):
                ax.text(j,i,f'{x:.3f}',ha='center',va='center',fontsize=8.5,color='white' if (x-low)/(high-low)>.59 else '#142D43')
    ax.set_xticks(range(len(names)),names,rotation=20,ha='right')
    ax.set_yticks(range(len(methods)),methods)
    for t in ax.get_yticklabels():
        if t.get_text()=='Sanqi_CGCG':t.set_weight('bold');t.set_color('#00796B')
    ax.set_title(title,loc='left',fontsize=14,fontweight='bold',pad=12,color='#11324C')
    ax.spines[:].set_visible(False)
    return img
with PdfPages(out/'差异表达图.pdf') as pdf:
    df=pd.read_csv(out/'差异恢复汇总.csv')
    order=['Dropout','Sanqi_CGCG']+sorted(set(methods)-{'Sanqi_CGCG'})
    for p in [10,20,30,40]:
        fig,ax=plt.subplots(figsize=(12,7.6),layout='constrained')
        img=heat(ax,df[df.遮蔽率==f'{p}%'],names,order,'F1',f'{p}% masking   /   Differential gene recovery')
        fig.colorbar(img,ax=ax,shrink=.7,label='Mean pairwise F1')
        fig.supxlabel('Reference: genes called in the unmasked matrix. Each contrast receives equal weight.',fontsize=10)
        pdf.savefig(fig);plt.close(fig)
    df=pd.read_csv(out/'模拟多组检验.csv')
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    fig.suptitle('Five-group test   /   Independent simulation reference',color='#11324C',fontsize=16)
    for ax,n in zip(axes.flat,['Mixture','NB','ZINB']):
        for m,c in zip(['True','Dropout','Sanqi_CGCG'],['#28496B','#C9683F','#00897B']):
            q=df[(df.数据集==n)&(df.方法==m)]
            if m=='True':ax.axhline(q.F1.iloc[0],ls='--',c=c,label='Unmasked')
            else:ax.plot([10,20,30,40],q.F1,'o-',color=c,label=m,lw=2)
        ax.set(xticks=[10,20,30,40],xlabel='Masking (%)',ylabel='F1',title=n)
        ax.grid(axis='y',alpha=.18)
        ax.spines[['top','right']].set_visible(False)
    axes[1,1].axis('off')
    axes[1,1].legend(*axes[0,0].get_legend_handles_labels(),loc='center',frameon=False)
    pdf.savefig(fig);plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(14,5.2),layout='constrained',sharex=True,sharey=True)
    fig.suptitle('Type   /   H1 relative to DEC   /   40% masking',color='#11324C',fontsize=15)
    for ax,(m,p) in zip(axes,[('True',0),('Dropout',40),('Sanqi_CGCG',40)]):
        fc,pv,q,h=load(('Type',m,p))
        assert contrasts('Type')==[('DEC','H1')]
        col=np.where(h[0],np.where(fc[0]>0,'#C56035','#167D86'),'#BEC9D3')
        ax.scatter(fc[0],-np.log10(q[0].clip(1e-300)),s=7,c=col,alpha=.67,linewidths=0)
        for a in [-.5,.5]:ax.axvline(a,c='#586B78',ls='--',lw=.8)
        ax.axhline(-np.log10(.05),c='#586B78',ls='--',lw=.8)
        ax.set_title(f'{m}   /   {h.sum()} calls',fontsize=11)
        ax.set_xlabel('log2 fold change')
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('-log10(BH adjusted P)')
    pdf.savefig(fig);plt.close(fig)
