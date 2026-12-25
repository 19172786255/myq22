# Zeisel 单细胞插补消融实验

源模型为仓库版本 6e7dc4c 的 Sanqi_CGCG.ipynb。输入为 ../data/Zeisel_dropout_40_gene_cell.csv，全部 2000 个基因 × 3005 个细胞。训练只读取 dropout。独立评估脚本按标签对齐 ../data/true_data.csv 并检查原始非零值完全保留。

## 文件

- Zeisel.xlsx 包含汇总和逐种子明细，summary.csv 与 metrics.csv 为相应的机器可读版本。A0.csv 为原始输入基线，seed 0 表示未训练。
- matrices/模型_种子.npz 含 prediction（基因 × 细胞，float32）、genes、cells。用 `python export_csv.py matrices/A7_1.npz` 导出带行列名的 CSV，省略参数会导出全部。A0 直接使用仓库原输入。
- 日志保存在 logs。复现时在干净的本目录副本中执行 `bash reproduce.sh`，保留同级 data 目录。Python 3.12、PyTorch 2.8.0 CPU、NumPy 2.3.5、pandas 2.2.3、scikit-learn 1.8.0、SciPy 1.17、threadpoolctl、openpyxl。不同输入或参数不可复用旧 cache。original.py 来自原 Notebook 的模型与训练单元，graphs.py 含旧版余弦图，model.py、fit.py 和 predict.py 实现消融。训练和预测均在 CPU 单线程上运行，多进程并行不同任务。为减少开销，按种子缓存图、按组缓存目标列，用批矩阵乘法做邻居加权求和，浮点舍入可能与原 Notebook 略有不同。

## 对照定义

固定种子 1–5，每次 42 轮，6 组，batch 192，AdamW（学习率 0.0015，权重衰减 0.07），余弦退火至 0.0004。按同一种子配对，同一组目标和批顺序。除 A3 外输入只用互补基因。原始非零值不变。

|编号|设置|
|---|---|
|A0|原始 dropout，不做插补。|
|A1 = A2-2|无图。保留 Mixer、基因全局基线、双分支和后验分布校准，无检索或图残差。|
|A2 = A2-1|使用 b5ec3ed 的 Sanqi_V2_Single_Final 原始复合余弦图替代 CGCG，保留自适应检索。|
|A3|目标仍分六批，图、键、Mixer、深度特征均使用全部基因，允许看到目标输入。|
|A4|直接用归一化共识边权，去掉 Query-Key 修正。|
|A5|单头预测非负表达均值 μ，邻居均值与全局均值插值作基线，使用带保留率 r 的加权泊松回归损失 rμ−y log μ，沿用原基因权重和缩放。直接填入 μ。双分支专用校准无法应用，比较时也参考 A6。|
|A6|同 A7 权重，直接输出 q m，q=(1−r)p/(1−rp)，无图残差、锚定、收缩或中位数校准。|
|Residual|同 A7 权重，在 A6 上仅加图残差，再输出 q m。|
|A7|完整 Sanqi-CGCG。|
|Hybrid|CGCG 和余弦图各占 50%，合并归一化边后取 top 32 重新归一化。|
|NoPrior|保留 CGCG 候选和残差，检索只用 Query-Key logits，去掉 log 边权项，用于单独检验权重先验。|

## 统计口径

每次先在指定区域展平，计算 Pearson 相关、平均绝对误差 L1、均方根误差 RMSE，再报告五次算术均值 ± 样本标准差（ddof=1）。A0 只计算一次。NA 表示常量向量导致相关系数无定义。未按真值选种子、选轮或调阈值。

- all 共 6,010,000 项，dropped 为输入零且真值正的 1,504,660 项，true_zero 为输入和真值均零的 2,248,348 项，observed 为输入非零的 2,256,992 项。
- positive_rate 为区域内预测严格大于 0.5 的比例。dropped 上是 Recall，true_zero 上是 FPR0。imputed_ratio 是全部原始零位上超过该阈值的比例。均以 0–1 表示。阈值只用于比例指标，不改变预测矩阵和误差。
