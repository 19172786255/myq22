from de import *
from tables import workbook
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score,roc_auc_score
from functools import lru_cache

@lru_cache(1)
def simulation(n):
    a=pd.read_csv(out/'模拟因子'/f'{n}.csv',index_col=0)
    assert np.array_equal(a.index,info(n)[0])
    return np.array([np.log2(a['DEFac'+b]/a['DEFac'+a0]) for a0,b in contrasts(n)])
def ratio(a,b):return a/b if b else np.nan
def evaluate(pred,fc,ref,ref_fc):
    tp=(pred&ref).sum()
    npred=pred.sum()
    nref=ref.sum()
    return [int(npred),int(nref),int(tp),ratio(tp,npred),ratio(tp,nref),ratio(2*tp,npred+nref),
        ratio(tp,npred+nref-tp),ratio(((fc*ref_fc>0)&pred&ref).sum(),tp),
        spearmanr(fc,ref_fc).statistic,abs(fc-ref_fc).mean()]
def ranked(q,reference):
    # Stable ordering of equal FDR values follows the input gene order.
    hits=np.cumsum(reference[np.argsort(q,kind='stable')])
    k=np.arange(10,1001,10)
    return [hits[99]/100,(hits[k-1]/k).mean()]
def load(t):
    with np.load(path(t),allow_pickle=False) as a:
        assert np.array_equal(a['genes'],info(t[0])[0]) and np.array_equal(a['contrasts'],contrasts(t[0]))
        fc,pv,q,deg=[a[j] for j in ('log2FC','pvalue','FDR','DE')]
        assert np.array_equal(deg,(abs(fc)>=.5)&(q<.05))
        assert np.allclose(q,false_discovery_control(pv,axis=1))
        return fc,pv,q,deg
def run_summary():
    rows=[];sim=[];top=[]
    keys=['数据集','方法','遮蔽率']
    fields=keys+['参考组A','目标组B','检出数','参考数','交集数','Precision','Recall','F1','Jaccard','方向一致率','logFC_Spearman','logFC_MAE','Top100命中率','平均排名命中率']
    for n in names:
        g=info(n)[0]
        ref_fc,_,_,ref=load((n,'True',0))
        for t in tasks(n):
            _,m,p=t
            fc,pv,q,deg=load(t)
            for j,(a,b) in enumerate(contrasts(n)):
                brief=[n,m,f'{p}%',a,b]
                rows.append(brief+evaluate(deg[j],fc[j],ref[j],ref_fc[j])+ranked(q[j],ref[j]))
                if n in ('Mixture','NB','ZINB'):
                    sf=simulation(n)[j]
                    expected=sf!=0
                    sim.append(brief+evaluate(deg[j],fc[j],expected,sf)+ranked(q[j],expected)+[roc_auc_score(expected,abs(fc[j])),average_precision_score(expected,abs(fc[j]))])
                if m in ('True','Sanqi_CGCG','Dropout'):
                    ids=np.flatnonzero(deg[j])
                    for rank,k in enumerate(ids[np.lexsort((g[ids],-abs(fc[j,ids]),q[j,ids]))[:20]],1):
                        top.append(brief+[rank,g[k],fc[j,k],pv[j,k],q[j,k],ref_fc[j,k],int(ref[j,k])])
        print('Checked',n,flush=True)
    full=pd.DataFrame(rows,columns=fields)
    truth=pd.DataFrame(sim,columns=fields+['AUROC','AP'])
    marker=pd.DataFrame(top,columns=keys+['参考组A','目标组B','名次','基因','log2FC','P值','FDR','未遮蔽log2FC','未遮蔽检出'])
    assert len(full)==5590 and len(truth)==1950
    def avg(d):
        h=d.groupby(keys,sort=False)
        a=h.mean(numeric_only=True).reset_index()
        a.insert(3,'对比数',h.size().values)
        a.insert(4,'有效F1数',h.F1.count().values)
        return a.rename(columns={v:'平均'+v for v in ['检出数','参考数','交集数']})
    main=avg(full)
    simmain=avg(truth)
    for name,f in [('差异恢复明细',full),('模拟因子明细',truth),('差异恢复汇总',main)]:
        f.to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig')
    notes=[('覆盖范围','9 个数据集，585 份矩阵。每个数据集在所有参考类别之间做两两比较。每份未遮蔽矩阵仅分析一次。'),
    ('统计量','每细胞归一至 10000。log1p 后双侧 Mann–Whitney U 检验，按每个对比做 BH 校正。FDR < 0.05 且 |log2FC| ≥ 0.5。正值表示 B 组高于 A 组。'),
    ('未遮蔽参考','以相同检验在未遮蔽矩阵上检出的差异基因为参考。True 自比只用于核对。各组对比等权平均，空值表示分母为零或无定义，汇总跳过空值。'),
    ('模拟因子','Mixture、NB、ZINB 另按 GDCC 模拟器两组差异因子是否相等定义真值。AUROC 和 AP 用 |log2FC| 排序。两套参考分开报告。'),
    ('读表','Precision、Recall、F1、Jaccard 比较检出集合。方向一致率只统计共同检出的基因。logFC 相关和平均绝对误差覆盖所有基因。误差越低越好。'),
    ('基因列表','代表基因表列出 True、Dropout 和 Sanqi_CGCG 每个对比按 FDR 最低、绝对效应最大排序的前 20 个显著基因。全部方法全基因见逐基因结果。'),
    ('解释限制','同一批细胞的恢复基准。细胞不等于独立生物学重复，插补可能改变方差和显著性。结果不能替代独立样本验证。')]
    notes.append(('排名与负对照','按 FDR 从小到大排列，计算前 100 位的参考基因占比，以及前 10、20、…、1000 位占比的平均值。负对照在各数据集最大参考类内随机等分一次，检出比例不等同于实际 FDR。'))
    null=pd.read_csv(out/'同类随机分组.csv',dtype={'参考类':str})
    kw=pd.read_csv(out/'模拟多组检验.csv')
    notes.append(('模拟多组检验','另对 3 组模拟数据按五组 DEFac 有无变化定义真值。Kruskal–Wallis 检验，BH 校正后 FDR < 0.05 判为检出。AUROC、AP 使用负 P 值排序。'))
    workbook(out/'差异表达指标.xlsx','差异表达恢复  /  组间两两比较',notes,{'Sanqi对照':main[main.方法.isin(['True','Dropout','Sanqi_CGCG'])],'全部汇总':main,'模拟多组检验':kw,'模拟因子汇总':simmain,'每组比较':full,'模拟因子明细':truth,'同类随机分组':null,'代表基因':marker})
    print('verified',len(full),len(truth),len(marker))
if __name__=='__main__':run_summary()
