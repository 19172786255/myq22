from trajectory import *
from tables import workbook
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
def stats(t,v):
    stage=np.unique(t,return_inverse=True)[1]
    weights=2*rankdata(v)-len(v)-1
    opt=2*rankdata(stage)-len(v)-1
    pos=np.dot(stage,weights)/np.dot(stage,opt)
    den=0
    win=0.
    for a,b in combinations(np.unique(t),2):
        x=v[t==a]
        y=v[t==b]
        rank=rankdata(np.r_[x,y])
        win+=rank[len(x):].sum()-len(y)*(len(y)+1)/2
        den+=len(x)*len(y)
    rho=spearmanr(t,v).statistic
    tau=kendalltau(t,v).statistic
    return [rho,tau,pos,win/den,abs(rho),abs(tau),abs(pos)]
def load(t,fixed):
    n=t[0]
    c,time,idx=time_info(n)
    d=pd.read_csv(path(t,fixed))
    assert np.array_equal(c,d.cell) and np.array_equal(time,d.time)
    v=d.iloc[:,-5:].to_numpy()
    assert np.isfinite(v).all() and v.min()>=0 and v.max()<=1 and d.k.nunique()==1
    assert np.allclose(np.median(v,axis=1),d.DPT) and (v[idx,range(5)]==0).all()
    return d
def plots():
    with PdfPages(out/'拟时序图.pdf') as pdf:
        for n in ('Time','Klein'):
            unit='hours' if n=='Time' else 'days'
            methods=[('True',0)]+[(m,p) for p in [10,20,30,40] for m in ('Dropout','Sanqi_CGCG')]
            fig,ax=plt.subplots(3,3,figsize=(13,10),layout='constrained',sharey=True)
            fig.suptitle(f'{n}   /   Diffusion pseudotime by sampling stage',fontsize=17,color='#123759')
            for a,(m,p) in zip(ax.flat,methods):
                d=load((n,m,p),True)
                levels=np.unique(d.time)
                data=[d.DPT[d.time==t] for t in levels]
                col={'True':'#355a82','Sanqi_CGCG':'#00887f','Dropout':'#cc7037'}[m]
                for i,x in enumerate(data,1):
                    a.scatter(np.random.default_rng(13+i).uniform(i-.19,i+.19,len(x)),x,s=4,alpha=.19,color=col,linewidths=0,rasterized=True)
                a.plot(range(1,len(levels)+1),[np.median(x) for x in data],'-o',color=col,lw=2,ms=5)
                a.set_xticks(range(1,len(levels)+1),levels)
                a.set_title((f'{m} {p}%' if p else 'Unmasked')+f'    |    Spearman = {spearmanr(d.time,d.DPT).statistic:.3f}',fontsize=10,color=col)
                a.grid(axis='y',alpha=.18)
                a.spines[['top','right']].set_visible(False)
                a.set_ylim(-.04,1.04)
            fig.supxlabel(f'Sampling time ({unit})   /   Dots represent cells, lines connect stage medians',fontsize=10)
            fig.supylabel('Median pseudotime across five roots',fontsize=11)
            pdf.savefig(fig);plt.close(fig)
            fig,ax=plt.subplots(3,3,figsize=(13,10),layout='constrained')
            fig.suptitle(f'{n}   /   Diffusion maps colored by sampling stage',fontsize=17,color='#123759')
            for a,(m,p) in zip(ax.flat,methods):
                d=load((n,m,p),True)
                levels,t=np.unique(d.time,return_inverse=True)
                im=a.scatter(d.DC1,d.DC2,c=t,cmap=plt.get_cmap('viridis',len(levels)),s=6,alpha=.85,lw=0,rasterized=True)
                a.set_title(f'{m} {p}%' if p else 'Unmasked',fontsize=10)
                a.set_xticks([]);a.set_yticks([])
                a.spines[:].set_visible(False)
            cb=fig.colorbar(im,ax=ax,shrink=.7,ticks=range(len(levels)))
            cb.ax.set_yticklabels(levels)
            cb.set_label(unit)
            fig.supxlabel('DC1   /   Each panel fitted independently. Axis orientation may vary.',fontsize=10)
            fig.supylabel('DC2',fontsize=11)
            pdf.savefig(fig);plt.close(fig)
def main():
    rows=[];roots=[];stage=[]
    for n in ['Time','Klein']:
        cells,t,ix=time_info(n)
        for fixed in (True,False):
            mode='统一近邻' if fixed else '自适应近邻'
            ref=load((n,'True',0),fixed).DPT.to_numpy()
            for task in tasks(n):
                _,m,p=task
                d=load(task,fixed)
                v=d.DPT.to_numpy()
                key=[n,m,f'{p}%',mode,int(d.k.iloc[0])]
                vals=[]
                for i,k in enumerate(ix,1):
                    s=stats(t,d[f'root{i}'].to_numpy())
                    roots.append(key+[i,cells[k]]+s)
                    vals.append(s[0])
                rows.append(key+stats(t,v)+[spearmanr(v,ref).statistic,abs(v-ref).mean(),min(vals),max(vals)])
                for q in np.unique(t):
                    sub=v[t==q]
                    stage.append(key+[int(q),'小时' if n=='Time' else '天',len(sub),*np.quantile(sub,[.25,.5,.75])])
    keys=['数据集','方法','遮蔽率','建图方案','近邻数']
    metrics=['Spearman','Kendall_tau_b','POS','跨期一致率','绝对Spearman','绝对Kendall','绝对POS']
    allres=pd.DataFrame(rows,columns=keys+metrics+['与True秩相关','与True_MAE','起点最小rho','起点最大rho'])
    fixed=allres[allres.建图方案=='统一近邻']
    other=allres[allres.建图方案!='统一近邻']
    scores=pd.DataFrame(roots,columns=keys+['起点编号','起点细胞']+metrics)
    stages=pd.DataFrame(stage,columns=keys+['采样时刻','单位','细胞数','Q25','中位拟时序','Q75'])
    assert len(fixed)==len(other)==130 and len(scores)==1300 and len(stages)==1300
    assert fixed.groupby('数据集').近邻数.nunique().eq(1).all()
    assert np.isfinite(allres.iloc[:,4:].to_numpy()).all()
    for tag,frame in [('轨迹指标明细',allres),('各起点评估',scores),('各时间点分布',stages)]:
        frame.to_csv(out/(tag+'.csv'),index=False,encoding='utf-8-sig')
    notes=[('评估设计','Time 和 Klein 各 65 份矩阵。每份矩阵独立推断，统一近邻为主结果，自适应近邻为敏感性分析。'),
    ('建图','归一至 10000、log1p、30 主成分、近邻图、扩散映射、DPT。统一近邻取同一数据集全部输入满足连通所需候选近邻数的最大值。'),
    ('起点','每个数据集固定从最早阶段随机抽取五个起点，种子 42。每个细胞以五次拟时序中位数作为主结果。未使用时间标签选择基因或反转方向。'),
    ('主要指标','Spearman、Kendall τ-b 与参考采样时间比较。POS 用阶段编号差加权。跨期一致率为正确排序的跨期细胞对比例，拟时序平局计 0.5。'),
    ('方向','前三项保留正负号。绝对值仅用于与方向不定的轨迹评估对照。起点最小和最大 rho 为五个起点分别计算的 Spearman 范围。'),
    ('参考一致性','与 True 的秩相关及 MAE 仅衡量相同细胞与未遮蔽推断结果的接近程度。采样时间反映群体顺序，不能当作每个细胞的精确发育时间。')]
    workbook(out/'轨迹推断指标.xlsx','扩散拟时序  /  两套采样时间序列',notes,{'Sanqi对照':fixed[fixed.方法.isin(['True','Dropout','Sanqi_CGCG'])],'统一近邻':fixed,'自适应近邻':other,'各起点':scores,'各时间点':stages})
    plots()
    print('Verified',len(allres),'trajectory evaluations')
if __name__=='__main__':main()
