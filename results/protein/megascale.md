# MegaScale · Protein stability and epistasis

[Overview](../../README.md) · [中文首页](../../README.zh-CN.md) · [Scores](../../data/scores.csv) · [Intervals](../../data/paired.csv) · [Source index](../../data/sources.tsv)

The two [MegaScale](https://huggingface.co/datasets/RosettaCommons/MegaScale) benchmarks ask different questions. Single substitutions test transfer to held-out proteins. Double substitutions test new positions on proteins already represented in training. The two endpoints also use different sign conventions.

## Single-mutant stability prediction

The fitted sequence predictor estimates ΔΔG from sequence alone. Positive ΔΔG denotes destabilization. After removing wild-type controls, the fixed split contained 215,731 training, 27,328 development and 28,172 test substitutions. The 28 test proteins belonged to 21 official clusters. We computed Spearman ρ within each protein and took the median. MAE in kcal/mol pools all test substitutions.

| Method | Initial median ρ | Final median ρ ↑ | Pooled MAE ↓ |
|---|---:|---:|---:|
| Fitted sequence predictor | 0.44399 | 0.60802 | 0.66871 |
| Stability rules | 0.46219 | 0.49147 | 0.73710 |
| Stability rules with subgroup feedback | 0.46066 | 0.49780 | 0.69285 |
| Mean by substitution | — | 0.52164 | 0.70532 |
| Sequence-only trees | — | 0.55035 | 0.67061 |
| MLP | — | 0.45037 | 0.74493 |
| CNN | — | 0.43477 | 0.76162 |
| Structure-assisted trees | — | 0.65014 | 0.60524 |

Each search evaluated 30 candidates including the initial program. Only the first search could fit parameters to labels. The rule searches differed in the feedback available. The evaluator checked pre-test feedback and archives because two searches lacked independent selection timestamps. The MLP had not converged when its 15-epoch budget ended. The structure-assisted trees received extra information about the wild-type structure.

The fitted sequence predictor gained 0.16403 in median ρ over its initial program (95% interval 0.05559 to 0.21472). Its advantage over sequence-only trees was **0.05767**, with an interval of **−0.01256 to 0.08751**. That interval includes zero. The two MAEs differed by 0.00191. Both intervals use 10,000 paired resamples of the 21 clusters. [Scores and resampling units](../../data/paired.csv)

## Published protein model comparisons

We recomputed the median of 28 protein-level correlations in the [SPURS Figure 2 source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12830971.1/41467_2025_67609_MOESM4_ESM.xlsx). Worksheet `fig2b,c` contains the individual correlations. We took rows 2–29 from each column, preserving the workbook’s precision.

| Model | Inputs | Column | Median Spearman ρ ↑ |
|---|---|---|---:|
| ESM | Sequence | F | 0.45595 |
| FT-ESM | Sequence | G | 0.69940 |
| ProteinMPNN | Structure | E | 0.61490 |
| FT-ProteinMPNN | Structure | D | 0.76895 |
| ThermoMPNN | Structure | C | 0.76525 |
| SPURS | Sequence and structure | B | 0.82655 |

The [SPURS paper](https://www.nature.com/articles/s41467-025-67609-4#Fig2) counts 28,312 observations. BioHL removed 140 wild-type controls and scored 28,172 substitutions. The 28 protein names match. Mutation-level membership and training filters have not been matched. These are historical comparisons. [Reference data](../../data/references.csv)

## Double-mutant epistasis

Interaction is the measured change in unfolding free energy for a double mutant minus the sum of the two single-mutant changes. A positive interaction means the measured change exceeds the additive prediction. Each complete cycle contains the reference, two single mutants and a double mutant. The split held out position pairs and shared positions together, yielding 10,173 training, 11,110 development and 11,454 test cycles.

The test covers 56 position pairs on 28 reference proteins. We averaged absolute errors within each position pair, then equally across pairs within each protein, then equally across proteins. Cycles can share measurements.

| Method | Interaction MAE ↓ (kcal/mol) |
|---|---:|
| Fitted interaction model | 0.8433 |
| Competition rules | 0.8460 |
| Zero interaction | 1.0856 |
| Training median | 0.7508 |
| Calibrated sum of the fitted model’s single-mutant predictions | 0.7241 |
| Separate trees for single-mutant effects and interactions | 0.6854 |

The fitted model reduced MAE from 0.9454 to 0.8433 and the competition rules from 1.0253 to 0.8460. The fitted model still had 0.0925 higher MAE than the training median (95% interval 0.0393 to 0.1468 by reference protein). Both HL methods missed the prespecified criteria. The rules returned a positive interaction for every test cycle. Among 195 cycles with resolvable negative interactions in both enzyme measurements, the fitted model identified 46 and the rules identified none.

**Sources.** [Aggregate index](../../data/sources.tsv) under `single_test` and `single_intervals` for the held-out proteins, and `double_*` for the cycles. [Original double-mutant evaluation](../../reproducibility/megascale-double/archive/v6/README.md)

## 中文解读

单点突变任务留出整条蛋白。序列预测模型比初版提高了 0.16403，但和纯序列提升树相比，差值区间仍含零。文献对照取自 SPURS 的逐蛋白源表。相同的蛋白名称无法保证两项研究统计了完全相同的替换。

双点突变任务在已有测量的蛋白上留出新位置。交互模型和竞争规则都比初版更准，仍落后于直接使用训练集全局中位数的对照。竞争规则把所有交互都判成正值，漏掉了两种酶均支持的全部 195 个负向循环。
