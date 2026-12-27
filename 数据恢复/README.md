# 数据恢复

[GDCC-Impute 数据来源](https://github.com/lty10086/GDCC-Impute)。仅使用数据，不运行 GDCC。主压缩包中的 Dataset1 各遮蔽档真值一致，合并为一个。Klein、Kolodziejczyk、Time、Type 和 Zeisel 为实验数据，Dataset1、Mixture、NB 和 ZINB 为模拟数据，后三份取自 Diversity simulation。Zeisel 真值与本仓库 data/true_data.csv 完全相同。本次重新遮蔽。

各目录中 true_data.csv 是原始参考矩阵，行是基因、列是细胞。按 NumPy default_rng(42) 对每个矩阵的正值位置按行展开后随机排列，前 round(N×p) 个置零，N 为正值总数。四档嵌套，各方法共用相同输入。只用真值生成遮蔽矩阵和评估，模型只读取 dropout 文件。
