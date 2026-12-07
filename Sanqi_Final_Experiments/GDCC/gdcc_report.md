# GDCC 官方数据实验

最终名单为 16 种。方法、官方实现版本、原生预处理和逐条件状态见 `gdcc_method_audit.csv` 与 `gdcc_16_method_results.xlsx`。已完成 **86** 个方法–条件组合。Sanqi 完成 **9/9** 个兼容条件，使用种子 42、42 轮和六组互补上下文。Time 和 Type 保留原始小数。官方实现只接收整数 Count 时标记为不兼容。

| method | status | conditions |
| --- | --- | --- |
| ACimpute | failed | 6 |
| ACimpute | completed | 5 |
| AGimpute | failed | 5 |
| AGimpute | no validated reconstruction | 4 |
| AGimpute | incompatible: native preprocessing | 2 |
| CL-Impute | blocked: source unverified | 11 |
| CDSimpute | incompatible: native filtering removes rows/columns | 11 |
| AutoClass | completed | 11 |
| GE-Impute | completed | 11 |
| DeepImpute | completed | 11 |
| scImpute | completed | 9 |
| scImpute | incompatible: documented UMI input | 2 |
| CCI | blocked: source identity unverified | 11 |
| MAGIC | completed | 11 |
| FRMC | incompatible: normalized input required | 11 |
| iImpute | completed | 10 |
| iImpute | stopped before convergence | 1 |
| KNN-smoothing | completed | 9 |
| KNN-smoothing | incompatible: documented UMI input | 2 |
| scTAG | incompatible: native full-axis reconstruction unavailable | 11 |
| scTrilemma | blocked: official weights, vocabulary and ID alignment | 11 |
| Sanqi | completed | 9 |
| Sanqi | incompatible: integer-only decoder | 2 |

下面是 Sanqi 的逐条件数值。其他方法的重建、指标和状态见对比工作簿。

| condition | status | PCC-All | L1-All | RMSE-All | PCC-Dropped | L1-Dropped | RMSE-Dropped | ARI | NMI | Purity |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Dataset1/30% | completed | 0.999645 | 2.031154 | 4.960419 | 0.699580 | 6.673979 | 8.992591 | 0.085548 | 0.173487 | 0.354000 |
| Dataset1/40% | completed | 0.999327 | 3.537955 | 7.208187 | 0.604207 | 8.496837 | 11.170904 | 0.091368 | 0.182214 | 0.362000 |
| Dataset1/50% | completed | 0.998807 | 5.609597 | 10.114049 | 0.527449 | 10.729515 | 13.987865 | 0.095679 | 0.189861 | 0.366000 |
| Dataset1/60% | completed | 0.997904 | 8.624738 | 14.143548 | 0.455279 | 13.604781 | 17.763623 | 0.091368 | 0.182214 | 0.362000 |
| Dataset1/70% | completed | 0.996537 | 12.284783 | 18.950333 | 0.369462 | 16.792947 | 22.156268 | 0.095679 | 0.189861 | 0.366000 |
| Dataset1/80% | completed | 0.992857 | 18.310499 | 27.566945 | 0.250457 | 21.896905 | 30.146016 | 0.087514 | 0.178236 | 0.354000 |
| Klein | completed | 0.968171 | 0.597855 | 2.260714 | 0.897966 | 2.359401 | 4.767990 | 0.305620 | 0.420733 | 0.693044 |
| Kolodziejczyk | completed | 0.908568 | 274.264166 | 4193.245837 | 0.803752 | 908.174577 | 7751.464614 | 0.029082 | 0.025985 | 0.444602 |
| Time | incompatible: integer-only decoder | NA | NA | NA | NA | NA | NA | NA | NA | NA |
| Type | incompatible: integer-only decoder | NA | NA | NA | NA | NA | NA | NA | NA | NA |
| Zeisel | completed | 0.979451 | 0.685222 | 5.408725 | 0.924712 | 3.071434 | 12.406711 | 0.086037 | 0.234474 | 0.497837 |

PCC 按矩阵展平计算，L1 为逐项平均绝对误差，RMSE 为逐项均方根误差。同时保留全矩阵与实际删失位置指标。输入零位置以输出大于零判定为插补阳性。聚类使用原始预测计数、已验证的分组类别数和 K-means。Klein 的分组是发育日期，Dataset1 是模拟分组，Kolodziejczyk 是培养条件。差异表达按组内对组外的 Welch 统计量计算 Top-50 Jaccard 和全排序 Spearman。Klein 的配对轨迹使用 30 近邻和同一个 day-0 根细胞，比较两份矩阵的扩散伪时间。运行内存为 Python 进程截至该条件结束时的累计 RSS 高水位，外部子进程内存不包含在内。部分任务并行执行，耗时反映此次运行的共享 CPU 环境。基线保留原生表达重建，再把原始正计数还原后用统一评价程序评分。KNN-smoothing 的原生读出是邻域计数和，须谨慎解释与单细胞计数同列的绝对误差。

Time 与 Type 的官方注释逐条通过细胞 ID 中的时间或类型字段验证。Time 的辅助轨迹指标是预测伪时间与实际采样小时数的绝对 Spearman，与 Klein 的配对矩阵伪时间口径分别记录。Time 的表达恢复指标为空。矩阵轴复核和哈希见 `prediction_integrity.csv`。

图表位于 `gdcc_figures/`。图表按用户给定的白底、浅青蓝、淡紫灰和奶油黄规范输出 PNG（300 dpi）、PDF 与 SVG。
