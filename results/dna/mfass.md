# MFASS · Splicing variant effect prediction

[Overview](../../README.md) · [中文首页](../../README.zh-CN.md) · [Scores](../../data/scores.csv) · [Intervals](../../data/paired.csv) · [Source index](../../data/sources.tsv)

[MFASS](https://pmc.ncbi.nlm.nih.gov/articles/PMC6599603/) measures exon inclusion in a reporter assay. The predictor reads DNA, and the endpoint is a change in RNA splicing. We score a variant as positive when the reference inclusion index is at least 0.50 and inclusion drops by at least 0.50. The labels describe this assay alone.

## Matched AlphaGenome test

We matched 27,504 of 27,733 usable v2 observations to the [released AlphaGenome records](https://github.com/google-deepmind/alphagenome_research/blob/9c85e520a8482fcf66a43170c72cd40b8de00c68/colabs/variant_eval_examples.ipynb) with no conflicting labels. The [AlphaGenome chromosome split](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-025-10014-0/MediaObjects/41586_2025_10014_MOESM1_ESM.pdf#page=31) assigned 8,565 to training, 9,664 to development and 9,275 to testing. There were 381 test positives. One similar sequence background spanned the development and test partitions.

Three searches started from the same rule. Each produced 30 candidates. The protocol sent only the highest-scoring development program across all searches to the test set. The two rule searches used aggregate feedback and could not fit parameters to labels.

| Method | Development AP | Matched test AP ↑ |
|---|---:|---:|
| Shared initial rule | 0.355618 | — |
| Fitted splice classifier | 0.414506 | 0.374051 |
| Splicing rules | 0.381420 | — |
| Splicing rules with subgroup feedback | 0.378304 | — |
| AlphaGenome 1, archived scores | — | 0.471729 |
| All tied | — | 0.041078 |

Average precision (AP) weights precision by each increase in recall, grouping ties. We recomputed AP on exactly the same test rows for both predictors. The difference, HL minus AlphaGenome 1, was **−0.097678** with a 95% interval of **[−0.143536, −0.052789]** across 10,000 paired resamples of 526 connected groups. The 0.471729 is a subset score derived from archived predictions. The full archive uses a different denominator. [Matched scores](../../data/scores.csv) · [Paired analysis](../../data/paired.csv) · [Recovered aggregate evaluation](../../reproducibility/mfass/v33/archive/final-aggregate.json)

## IsoAlign and leave-one-chromosome-out evaluation

A separate study asked whether the two strategies could score variants on a chromosome omitted from fitting. [IsoAlign, Table 6](https://arxiv.org/html/2611.00241v1#A2.T6) provides a published comparison for this design. The BioHL study used the [MFASS v2 labels](https://github.com/KosuriLab/MFASS/blob/3b1b2bdaea828283508ba22cdd8d0c431ea70dea/scripts/snv/snv_data_clean.R). Of 28,972 records, 1,239 lacked a usable label. We omitted them and retained 27,733 observations, including 1,050 positives.

### Two HL strategies and two readouts

The **sequence ensemble** learned context features within each training fold and averaged logistic regression and shallow boosted trees. The **splice competition model** combined estimates of latent states using terms for competition and saturation. The latter is a mechanistic hypothesis. The assay did not measure those states directly.

The shared readout uses fixed representations of 381 and 225 features, respectively. We standardized features within each training fold and fitted class-balanced L2 logistic regression with `C = 1`. Each native predictor also uses information absent from its fixed representation. The change in score therefore combines differences in features and in the final scoring function.

| Evaluation | Variants / positives | Sequence ensemble · logistic AP | Splice competition · logistic AP | Sequence ensemble · native AP | Splice competition · native AP |
|---|---:|---:|---:|---:|---:|
| Six chromosomes held out together | 7,345 / 246 | 0.2341 | 0.2238 | 0.3941 | 0.3526 |
| Same six chromosomes scored by LOCO | 7,345 / 246 | 0.2386 | 0.2324 | 0.3989 | 0.3504 |
| Full 24-fold LOCO | 27,733 / 1,050 | 0.2230 | 0.1970 | 0.3802 | 0.3208 |

The six-chromosome holdout was evaluated before LOCO. The first two rows share variants. Full LOCO gives each variant one out-of-fold prediction, but 18 of the chromosomes were used in method development. One fold had zero positives. Pooled AP includes every fold. The original cross-machine reproducibility check failed for the sequence ensemble. These are supplementary scores in a fixed environment.

### Pretrained representations

The table uses **only the MFASS CLS and Mul columns** in [IsoAlign v1, Appendix B, Table 6](https://arxiv.org/html/2611.00241v1#A2.T6). Both use LOCO logistic regression. CLS takes the difference between reference and alternate sequence embeddings, with a representative token for models without CLS. Mul takes their element-wise product. The paper scores cosine and L₂ distances directly, so they are omitted here.

| Model | CLS · AUPRC ↑ | Mul · AUPRC ↑ |
|---|---:|---:|
| DNABERT-2 | 0.05 | 0.04 |
| Caduceus-PS | 0.13 | 0.10 |
| NTv3-650M | 0.08 | 0.07 |
| Evo2-1B-base | 0.16 | 0.10 |
| Evo2-7B-base | 0.13 | 0.13 |
| NTv2-500M | 0.05 | 0.04 |
| NTv2-500M + DP-JEPA (CLIP) | 0.18 | 0.08 |
| AlphaGenome | 0.32 | 0.23 |
| AlphaGenome + DP-JEPA (CLIP) | 0.36 | 0.21 |

The nearest comparison is BioHL’s full LOCO **logistic** column. Its pooled AP values are 0.2230 and 0.1970. Integrating the same pooled precision–recall curves by the trapezoidal rule yields 0.2224 and 0.1963. For the native predictors those trapezoidal values are 0.3796 and 0.3203.

IsoAlign reports 28,972 variants and 1,050 positives. The exact rows, handling of unknown labels and AUPRC aggregation could not be verified. We therefore report the paper’s numbers separately and compute no paired difference or cross-study rank. The AlphaGenome embedding probe in this table also differs from the archived AlphaGenome 1 task scores used in the matched test.

**Sources.** [Published baselines with cell locations](../../data/references.csv) · [Evaluation records](../../data/sources.tsv). The `splice_test` source covers the matched comparison. `splice_loco` and `splice_loco_report` cover the independent holdout and full LOCO. [Scoring notes](../../data/README.md)

## 中文解读

正式测试只给开发集最佳的剪接分类器评分。它与 AlphaGenome 1 用完全相同的 9,275 条记录计算 AP，可以做配对比较。另一项实验分别评估序列集成模型和剪接竞争模型，先单独留出六条染色体，再逐条染色体交叉验证。后两项评测共享部分样本。

与 IsoAlign 表 6 对照时，最接近的是完整 24 折的统一逻辑回归结果。我们排除了缺少有效 v2 标签的 1,239 条记录。原文没有给出可核对的完整成员和积分汇总细节，所以不能据这两张表给各模型排名。原生程序还使用了统一读出所没有的信息，不能把 AP 差距全归给分类器。
