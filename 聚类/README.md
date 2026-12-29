# 单细胞聚类评估

[下载聚类指标汇总.xlsx](聚类指标汇总.xlsx) · [查看全部明细 CSV](聚类指标明细.csv) · [细胞标签](标签/) · [聚类结果](聚类结果/)

9 个数据集各有 1 份未遮蔽真值矩阵、4 份遮蔽输入和 60 份插补矩阵，共 585 组。每组单独建图和聚类。工作簿包含说明、全部明细、Sanqi_CGCG 对照和 9 张分表。表中 True 在四档重复展示，明细仅计一次。Dropout 表示插补前的输入。所有预测都直接读取[数据恢复](../数据恢复/)中的已存矩阵，本轮未重新插补或训练 GDCC。

## GDCC 评估流程

依据 [GDCC-Impute 的 Impute.py 第 35–115 行](https://github.com/lty10086/GDCC-Impute/blob/0673d9a9c2860b5f7dacc6eee4e1ef886fc9dc1a/Impute.py#L35-L115) 和[调用位置](https://github.com/lty10086/GDCC-Impute/blob/0673d9a9c2860b5f7dacc6eee4e1ef886fc9dc1a/Impute.py#L251-L278)。模拟数据脚本采用同一评估函数。训练过程中的 PCA、Leiden 和谱聚类没有加入下游评估。

1. 按标签核对细胞顺序，原始基因 × 细胞矩阵转为细胞 × 基因。对真值、遮蔽输入、各方法原生预测分别用 Scanpy 的 normalize_total 将每个细胞总量归一到 10,000，然后取自然对数 log1p。没有额外筛选基因、回填非零值或反变换。
2. 调用 `sc.pp.neighbors(n_neighbors=5, n_pcs=40, use_rep='X')`。指定 X 后使用完整的归一化对数表达矩阵，未先取 40 个主成分。
3. Scanpy 二维 UMAP 使用默认种子 0。在 UMAP 坐标上用 K-means 聚类，K 取参考标签中的类别数，随机种子 1，n_init=10。标签提供 K，不参与建图或嵌入。
4. 对照参考标签评分。GDCC 发布的函数输出三位小数，本表按三位显示但保留完整精度。单次种子结果不能用于推断统计显著性。真值表达矩阵也单独聚类，参考标签来自外部注释，因此真值行的得分未必最高。

| 指标 | 含义 |
|---|---|
| ARI | 调整兰德指数，校正随机分区的一致性 |
| JI | 同类且同簇的无序细胞对数除以同类或同簇的细胞对数。通过列联表计数，与原作者逐对计数等价 |
| NMI | 归一化互信息，采用算术平均归一化 |
| PS | 聚类纯度，各预测簇中最大参考类别人数之和除以细胞总数 |
| ASW | 在二维 UMAP 上按**参考标签**计算平均欧氏轮廓系数，衡量参考类别在嵌入中的分离程度 |

五项指标均越大越好。ASW、ARI 允许负值。对照同一数据集、同一遮蔽率的 Dropout 行判断插补带来的变化。不同方法的原生输出尺度可能不同，例如 AutoClass 已输出对数表达。统一执行上述 GDCC 处理，未另行还原。SAVER-null 采用均值先验，DrImpute 使用 nstart=10，详见[上游配置](../数据恢复/直接输入说明.md)。

## 核验与运行说明

- 对 585 份矩阵分别保存细胞顺序、UMAP 坐标和簇编号。独立复核时用细胞对混淆矩阵计算 JI，按预测簇统计多数类别计算 PS，并重算 ARI、NMI 和 ASW。
- 使用 GDCC 原始评估函数抽查 Zeisel 真值和 10% 遮蔽的 Sanqi_CGCG 结果，五项指标按原函数的三位小数输出均一致。
- 本轮日志出现 22 次 UMAP 谱初始化失败警告，UMAP 自动改用随机初始化。另有部分邻居图不连通或谱求解未达到容差的警告。没有添加扰动、改变参数或按得分筛选运行。该次数是警告事件数，不能直接当作受影响的矩阵数。不同软件版本和数值环境可能影响嵌入和聚类。

## 参考标签

真值文件和 GDCC 数据源逐字节比对。标签来自同一版本的 [datasets.rar](https://github.com/lty10086/GDCC-Impute/blob/0673d9a9c2860b5f7dacc6eee4e1ef886fc9dc1a/datasets.rar) 及 [Diversity simulation/datasets](https://github.com/lty10086/GDCC-Impute/tree/0673d9a9c2860b5f7dacc6eee4e1ef886fc9dc1a/Diversity%20simulation/datasets) 中各组的 labels.csv。标签文件保留原类别名，计算时按类别编码为从 0 开始的整数。

| 数据集 | 细胞数 | K | 对齐方法 |
|---|---:|---:|---|
| Dataset1、Mixture、NB、ZINB | 各 500 | 5 | 模拟组 Group1–5，标签行号与 Cell 编号逐一对应。Dataset1 各遮蔽目录的标签一致 |
| Klein | 2717 | 4 | 逐个比对 Cell ID |
| Kolodziejczyk | 704 | 3 | 标签 ID 加后缀 s 后逐个比对 |
| Time | 758 | 6 | 读取列 0 的时间字符串，逐个核对细胞名时间前缀 |
| Type | 350 | 2 | 读取 Label 列的 H1、DEC，逐个核对细胞名前缀 |
| Zeisel | 3005 | 7 | 逐个比对 Cell ID |

Time 在 GDCC 说明中用于轨迹分析，这里按本次实验要求对四档遮蔽数据做聚类。其标签表示采样时间，不应解释成细胞类型。GDCC 主脚本的默认标签读取仅覆盖 x 或数值 Label，本次扩展读取 Time 和 Type 的字符串标签。原脚本注释了未插补基线，且不报告 True 的聚类分数，本次对两者都保存结果。

## 复现

在本目录用 Python 3.12 和 requirements.txt 所列版本执行 `python cluster.py`，再执行 `python report.py`。前者默认跳过已经保存且输入校验一致的结果，如需重算请先将聚类结果目录移到其他位置。后者从坐标和簇编号重新计算并校验指标，导出明细与 Excel。

每个 NPZ 中的 cells、y、cluster、umap、scores、sha256 依次保存细胞名、参考类别编码、预测簇、二维坐标、按 ARI/JI/NMI/PS/ASW 排列的分数、输入校验值。真值及遮蔽输入校验原 CSV，预测矩阵校验按行排列的数值字节。不同矩阵独立拟合，簇编号和 UMAP 坐标轴不能跨图直接比较。

```python
import numpy as np
import pandas as pd
with np.load("聚类结果/Zeisel/40_Sanqi_CGCG.npz", allow_pickle=False) as z:
    cells = pd.DataFrame({"cell": z["cells"], "label_code": z["y"],
                          "cluster": z["cluster"], "UMAP1": z["umap"][:,0],
                          "UMAP2": z["umap"][:,1]})
print(cells.head())
```
