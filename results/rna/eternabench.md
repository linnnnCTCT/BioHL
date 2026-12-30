# EternaBench · RNA chemical reactivity prediction

[Overview](../../README.md) · [中文首页](../../README.zh-CN.md) · [Scores](../../data/scores.csv) · [Intervals](../../data/paired.csv) · [Source index](../../data/sources.tsv)

On [EternaBench](https://github.com/eternagame/EternaBench/tree/3f68978c357f1158d681df59ee7a9d5b9bd2a4f2), the predictor ranks the measured chemical reactivity of two positions and estimates each construct’s reactivity profile. Chemical reactivity alone cannot uniquely determine base pairing. [Original study](https://doi.org/10.1038/s41592-022-01605-0)

The fixed split contained 514 training, 258 development and 377 test constructs. The full test covers 18,321 positions and 118,431 comparisons. The revised rules were the last valid prespecified milestone. A later submission exceeded the code limit and received no score.

| Method | Pairwise agreement ↑ | Difference MAE ↓ | Profile MAE ↓ | Profile Pearson ↑ |
|---|---:|---:|---:|---:|
| Initial reactivity rules | 59.91% | 0.44624 | 0.37295 | 0.51401 |
| Revised reactivity rules | 59.15% | 0.45925 | 0.37816 | 0.52952 |
| Calibrated EternaFold B | 58.83% | 0.43628 | 0.34741 | 0.55713 |
| Calibrated Vienna 2 | 56.73% | 0.44526 | 0.36060 | 0.51215 |

The mean signed error moved from −0.17077 to +0.00004. Overestimates and underestimates largely canceled. Both absolute errors increased. The initial rules ranked pairs more accurately, while calibrated EternaFold B had lower MAE on the differences and the full profiles.

## Direct answers on a smaller subset

A language model answered 48 prespecified comparisons across 16 constructs. It reached 51.85% agreement against 67.59% for the initial rules. Filtering by the prespecified measurement uncertainty criterion left 29 comparisons from two experimental groups. On that subset the ranking reversed, at 68.19% for direct answers and 65.56% for the rules.

**Sources.** [Original evaluation](../../reproducibility/eternabench/archive/v15/README.md) · [Source entry](../../data/sources.tsv) `reactivity_report`

## 中文解读

修订后，平均有符号偏差几乎为零，正负误差相互抵消了。配对方向一致率却从 59.91% 降到 59.15%，差值和整条反应性曲线的 MAE 都变大。直接作答只测了 16 个构建体，按测量不确定性筛选后，直接作答和初版规则的排名发生反转。
