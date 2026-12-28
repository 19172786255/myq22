# 数据恢复

[GDCC-Impute 数据来源](https://github.com/lty10086/GDCC-Impute)。仅使用数据，不运行 GDCC。主压缩包中的 Dataset1 各遮蔽档真值一致，合并为一个。Klein、Kolodziejczyk、Time、Type 和 Zeisel 为实验数据，Dataset1、Mixture、NB 和 ZINB 为模拟数据，后三份取自 Diversity simulation。Zeisel 真值与本仓库 data/true_data.csv 完全相同。本次重新遮蔽。

各目录中 true_data.csv 是原始参考矩阵，行是基因、列是细胞。按 NumPy default_rng(42) 对每个矩阵的正值位置按行展开后随机排列，前 round(N×p) 个置零，N 为正值总数。四档嵌套，各方法共用相同输入。只用真值生成遮蔽矩阵和评估，模型只读取 dropout 文件。

## 指标与进度

[全部指标.xlsx](全部指标.xlsx) 和各子文件夹的 指标.xlsx 按行标明完成状态。仅有数字的行可用于比较。空白不表示零。Input 为对应遮蔽输入基线。PCC 为全矩阵展平的 Pearson 相关，RMSE 为均方根误差，L1 为平均绝对误差。一次遮蔽、一次运行，不是多种子均值。模拟数据和实验数据应分别解读。

- “方法输出”按各模型恢复到原表达尺度后的矩阵直接计算，保留方法对非零值的改动。“统一保留非零”仅在输入为零的位置采用非负预测，其他位置统一保留输入。两张表都使用全矩阵。“核验”记录方法输出转 float64 后按行序字节的 SHA256。
- Sanqi_CGCG 使用仓库 6e7dc4c 版本，42 轮，6 组，种子 42；为容纳 Type、Time 的小数，放宽整数检查，以 float32 计算并恢复原始非零值。
- CPU 实验设置。kNN-smoothing 用 k=15 并除以 15 将邻居总和转回单细胞尺度。FRMC 使用 log1p 和 fullSVT 后逆变换，不执行演示脚本附加的二次遮蔽。AutoClass 逆变换对数和文库大小。MAGIC、GE-Impute 用输入表达尺度。scImpute 用 Kcluster=5。DeepImpute 对有方差的目标基因建模，无法训练的常量保留输入。I-Impute 在大矩阵上省略权重为零的回归列。
- 部分方法有适配，不能视为官方默认参数的性能。AcImpute 向量化扩散，将源码未初始化的跳过位置置零。AGImpute 使用 CPU、img_size=8、GAN 10 轮、batch 4、全基因候选，修正按基因列计算零比例的索引，逆变换 log1p 与每万计数归一化。CDSImpute 为依据作者 R 代码的 Python 实现，按原规则计算三种相似度并按细胞顺序填补，修正异常细胞下标和全局变量引用，过滤位置保留输入。scDDI 使用作者 R 概率模型（小数数据用 Gamma-Normal），向量化加权相似度，按无剪枝一维回归树的近邻规则加速预测，未逐项验证与原脚本等价。
- CCI 已确认使用 wanlinjuan/CCI，按示例抽样 5 次，使用默认 4 类。CL-Impute 尚待核实代码，未以其他方法替代。

## 中断后续跑

在保留上述指标表的工作区，用 Python 3.12（需 numpy、pandas、openpyxl）将本目录下的 续跑 文件夹复制为 /workspace/recovery，仓库位于 /workspace/myq22。在 /workspace/recovery 执行 bash setup.sh 后，分别执行 bash queue.sh CCI、bash queue.sh DeepImpute、bash queue.sh AGImpute、bash queue.sh scImpute、bash queue.sh scDDI。python -B report.py 仅合并新生成的文件，保留历史记录。历史指标对应的原始预测数组没有提交。请勿直接用 evaluate.py 覆盖历史结果，它要求 pred 下有全部预测。CL-Impute 所给的 yuchen21-web/Imputation-for-scRNA-seq 地址目前返回 404，未运行。
