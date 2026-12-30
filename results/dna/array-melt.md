# Array Melt · DNA hairpin folding free energy

[Overview](../../README.md) · [中文首页](../../README.zh-CN.md) · [Scores](../../data/scores.csv) · [Intervals](../../data/paired.csv) · [Source index](../../data/sources.tsv)

The input is a DNA sequence and its specified secondary structure. The target is signed folding free energy at 37 °C (ΔG₃₇). More negative values indicate more favorable folding. All errors below are raw mean absolute errors (MAE) in kcal/mol on the corrected array measurements.

We used [the authors’ original membership files](https://github.com/GreenleafLab/nnn_paper/tree/3c1a7d86988c4fd040e210496f940f56aae883cc) for all comparisons. There were 24,979 training, 1,315 development and 1,438 test hairpins. The test set includes all 54 array observations that overlap UV measurements. Only their array values enter the score.

## Original test set

![Test error for the two HL strategies and the archived and refitted controls](../../figures/hairpins-en.svg)

| Method | Test MAE ↓ | Source of the score |
|---|---:|---|
| Ridge regression | 0.169093 | Open-ended HL, supervised sequence and structure features |
| GNN | 0.183115 | [Figure 5 notebook](https://github.com/GreenleafLab/nnn_paper/blob/nnn/01.5_Figure5.ipynb), stored MAE |
| Stem context model | 0.217072 | Mechanism-driven HL, fitted energy terms |
| Stem asymmetry model | 0.253675 | Mechanism-driven HL, three extra parameters |
| Rich refit | 0.326748 | Local energy terms fitted in this study |
| Closest lookup | 0.34 | [Ke et al., Table 1](https://www.nature.com/articles/s41467-025-60455-4.pdf#page=11) |
| Rich | 0.35 | Table 1 |
| dna24 | 0.67 | Table 1 |
| dna04 | 1.07 | Table 1 |

The paper rounds the GNN score to 0.18. Using the [stored value](../../data/references.csv) of 0.1831150759565767 gives a gap of 0.014022 kcal/mol, or **7.66% lower MAE** for ridge regression. The stem context model scored about 38% below the paper’s Rich model and 18.5% above the GNN. The original predictors were not rerun. Their published scores support point comparisons only.

## Development comparisons

Astra represented recurring local sequence and structural environments explicitly. With those features fixed, it solved a regularized linear system. The [original GNN](https://github.com/GreenleafLab/nnn_paper/blob/nnn/nnn/gnn.py) learned a representation from the molecular graph. Both approaches used folding enthalpy (ΔH) and melting temperature (Tₘ) as supervised targets. The ridge predictor also selected among enthalpy transformations according to local stem interruptions. It needs no measured thermodynamic inputs at inference.

| Ridge features | Count | Direct ΔG₃₇ | From ΔH and Tₘ | Structure-dependent targets |
|---|---:|---:|---:|---:|
| Coarse counts | 15 | 0.53062 | 0.51225 | 0.51189 |
| Local context | 2,651 | 0.25867 | 0.24100 | 0.24049 |
| Full context | 12,674 | 0.19164 | 0.17991 | 0.17947 |

All nine cells are MAE on the same 1,315 **development** hairpins. With direct prediction, the full representation cut MAE by 63.9% relative to coarse counts. Holding the full representation fixed, predicting thermodynamic targets cut another 6.1%. The final choice of enthalpy transformation changed MAE by 0.00044. These comparisons explain differences among the ridge models. They cannot isolate the cause of the gap to the GNN. [Development scores](../../data/scores.csv) · [Original aggregate table](../../reproducibility/array-melt/v7/evaluation/development_diagnostics.csv)

## Which terms helped the energy model?

The **Rich refit** uses 1,395 local energy terms on top of a salt-corrected Mathews baseline at 88 mM. It was fitted here and differs from the paper’s Rich parameterization. The two mechanism-driven models fit these shared terms again along with their additional parameters.

- **Stem asymmetry model.** Three extra parameters describe the difference in GC pairing between the free and loop ends of a stem, the asymmetry of the stretches next to a GT/TG mismatch, and a smooth upper limit on the observed energy under weak folding.
- **Stem context model.** This model adds 199 energy parameters and one response parameter to the Rich refit. It distinguishes the lengths and GC content of paired stretches on either side of a defect, end stacking and the environment around a mismatch.

The following ablations removed one term or family of terms, then refitted the others. Each value is the increase in development MAE. The effects overlap and cannot be added.

| Energy model | Removed term | Increase in MAE |
|---|---|---:|
| Stem asymmetry | GC difference between the two ends | +0.03701 |
| Stem asymmetry | Weak-folding response | +0.03614 |
| Stem context | Weak-folding response | +0.02515 |
| Stem context | Paired stretches flanking a defect | +0.02020 |

On the same historical **test** set, the stem context model reduced MAE by **33.6%** against the Rich refit. We resampled 559 ordered scaffolds 5,000 times for the [paired intervals](../../data/paired.csv).

| Left minus right | ΔMAE | 95% interval |
|---|---:|---:|
| Stem context − Rich refit | −0.10968 | [−0.12923, −0.09176] |
| Stem asymmetry − Rich refit | −0.07307 | [−0.08867, −0.05850] |
| Stem context − stem asymmetry | −0.03660 | [−0.04612, −0.02756] |

## What the matched pairs show

We first matched test hairpins by category and secondary structure. We then required equal base composition and identical flanking scaffolds. This left 901 hairpins in 182 groups and 2,961 pairs. Giving every group equal weight, the initial open-ended rule chose the more stable hairpin in 55.1% of comparisons. Ridge regression reached **83.8%**. Every test category and structure combination had appeared in training. All 1,043 hairpins with both flanks annotated had familiar scaffold combinations.

The energy models faced a different question. Could they distinguish mismatch positions after matching local energy terms? Across 13 pairs in 11 backgrounds, the stem context model reduced the MAE of the energy difference from 0.66112 to 0.22778. Requiring the same **ordered paired scaffold** left only two pairs. Both models got the direction right but overestimated the magnitude. This leaves the physical origin of the position effect unresolved.

An earlier rule-only study prohibited fitting to labels. Revisions reduced its test MAE from 0.96764 to 0.69007 while matched direction agreement stayed near 56.4%. In that study the evaluator replayed 62 development submissions across both groups and reproduced fitted assets for 30 open-ended programs. The later fitted energy study reused the historical test split.

**Sources.** The [source index](../../data/sources.tsv) associates the original split and ridge diagnostics with `array_*`, the energy test and bootstrap with `energy_test` and `energy_intervals`, and the refitted ablations with `energy_analysis`. [Evaluation notes](../../data/README.md) explain which private artifacts were available.

## 中文解读

结构特征岭回归与论文 GNN 都先预测焓和熔点。两者的区别主要在于如何表示序列与结构。前者显式统计反复出现的局部环境。开发集上，换用完整特征带来的 MAE 降幅最大。论文只留下 GNN 的汇总成绩，无法据此确定两种方法在测试集上的差距来自哪一项改动。

茎区不对称模型只给重拟合的 Rich 参照增加三个参数。茎区上下文模型进一步区分缺陷两侧的配对环境。删去两侧连续茎段的描述再拟合，开发集 MAE 增加 0.02020。若要求完整有序骨架相同，测试集上只剩两对可供比较。两个模型都判对了方向，却高估了差值。现有证据还不足以认定某一种位置机制。
