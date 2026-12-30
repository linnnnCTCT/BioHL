# GSM355007 · Nucleosome enrichment prediction

[Overview](../../README.md) · [中文首页](../../README.zh-CN.md) · [Scores](../../data/scores.csv) · [Intervals](../../data/paired.csv) · [Source index](../../data/sources.tsv)

Given a 150-nucleotide yeast oligonucleotide, predict the in vitro enrichment measured by [Kaplan et al.](https://doi.org/10.1038/nature07667). We evaluate the rank correlation with `LogRatio_Counts` from [GSM355007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM355007). The split contains 8,347 training, 1,849 development and 2,407 test oligos after collapsing reverse-complement equivalents.

## Sequencing readout

The regression ensemble combines quadratic regression, local slopes and residual trees. The main control gives ordinary ridge regression the same 219 features. Each difference below is the ensemble’s Spearman ρ minus the comparison method’s ρ.

| Method | Spearman ρ ↑ | Paired difference and 95% interval |
|---|---:|---:|
| Earlier HL predictor | 0.4089 | +0.0449 [0.0262, 0.0630] |
| SVR | 0.4103 | +0.0435 [0.0236, 0.0638] |
| MLP | 0.4134 | +0.0404 [0.0225, 0.0591] |
| Regression ensemble | 0.4538 | — |
| Same-feature ridge | 0.4490 | +0.0048 [−0.0014, 0.0110] |

Two independent searches considered 90 candidates each. Development and cross-validation criteria selected finalists. The higher development ρ determined the entry for testing. The study reused four test chromosomes from the earlier experiment. The paired bootstrap resampled 231 blocks within chromosomes. The interval against ridge includes zero.

On microarray measurements of the same sequences, the ensemble reached 0.4966, a gain of 0.0146 [0.0082, 0.0208] over ridge. None of the external fly measurements met the ensemble’s length requirement.

## Physical rules

A separate study restricted the search to physical rules without supervised fitting. Spearman ρ rose from 0.2387 to 0.3807, an increase of 0.1420 [0.1118, 0.1728]. Ranking by GC count alone reached 0.3868. Within equal-GC pairs, ordering accuracy fell from 54.77% to 53.89%. The overall increase mainly reflected comparisons between sequences with different GC counts.

**Sources.** [Aggregate index](../../data/sources.tsv) under `nucleosome_*` · [Regression controls](../../reproducibility/nucleosome/archive/v2/nucleosome-evaluation/README.md) · [Physical rule evaluation](../../reproducibility/nucleosome/archive/v4/evaluation/REPORT.md)

## 中文解读

把相同的 219 个特征交给岭回归后，回归集成模型在测序读数上的优势只剩 0.0048，区间含零。在同一批序列的芯片读数上，差距为 0.0146，区间不含零。这项研究复用了先前的四条测试染色体。另一次物理规则实验的整体相关性有所提高，但在 GC 数相同的序列之间，判断高低的正确率略有下降。
