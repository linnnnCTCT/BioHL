# Data and verification

[English overview](../README.md) · [中文首页](../README.zh-CN.md) · [Scores](scores.csv) · [Paired differences](paired.csv) · [Published baselines](references.csv) · [Method names](methods.csv) · [Sources](sources.tsv)

This repository summarizes existing evaluations of frozen programs. The English and Chinese overviews use descriptive method names. [methods.csv](methods.csv) maps each pair of `panel` and `method` to its identifiers in the source aggregates. The names describe the programs in this report. They do not designate new model releases. Codes can recur in unrelated studies, so use both fields when looking up a result.

## Reading the tables

| File | Unit of a row | Interpretation |
|---|---|---|
| [scores.csv](scores.csv) | One panel, metric and method | `n` and `unit` describe coverage. `better` gives the preferred direction. Fractions use a 0–1 scale. |
| [paired.csv](paired.csv) | One contrast within a panel and metric | `delta` is left minus right. `lo95` and `hi95` give the original 95% interval. See `resampling_unit` before interpreting it. |
| [references.csv](references.csv) | One method, readout and published or rescored metric on one benchmark | `comparison` identifies how closely the baseline matches BioHL. `locator` and `url` point to the relevant source. |
| [methods.csv](methods.csv) | One method in one panel | Links the descriptive names to the previous summary and original program labels. |
| [sources.tsv](sources.tsv) | One original file or evaluator record | Git revision or evaluation date, SHA-256 and verification status. |

Energy MAE is in kcal/mol. RNA errors retain the assay’s reactivity scale. A negative difference favors the left method for MAE. Positive differences favor it for AP, Q3 and correlations. The intervals condition on the chosen programs and data. They exclude selection uncertainty. `paired_as_reported` marks a contrast where the available summary did not identify a finer resampling unit.

## Seven tasks by input

| Input | Study | Panels in scores.csv | What the scores cover |
|---|---|---|---|
| DNA | [Array Melt](../results/dna/array-melt.md) | `array_melt_test`, `array_melt_pairs`, `array_melt_dev`, `array_melt_energy` | Only the original paper split. The energy study reused its test set. |
| DNA | [MFASS](../results/dna/mfass.md) | `mfass_dev`, `mfass_test`, `mfass_holdout_*`, `mfass_loco_*` | DNA variants with a splicing endpoint. The matched test and LOCO use different protocols. |
| DNA | [GSM355007](../results/dna/nucleosome.md) | `nucleosome_*` | Two readouts on the same oligos. The study reused a historical test set. |
| Protein | [MegaScale single mutants](../results/protein/megascale.md) | `megascale_single` | Held-out proteins. Median ρ weights proteins equally. MAE pools substitutions. |
| Protein | [MegaScale double mutants](../results/protein/megascale.md#double-mutant-epistasis) | `megascale_double`, `megascale_negative` | Held-out positions on familiar proteins. Multiple cycles share measurements. |
| Protein | [Three-state prediction](../results/protein/secondary-structure.md) | `secondary_structure`, `secondary_structure_subset` | Direct answers cover only the nine-chain subset. |
| RNA | [EternaBench](../results/rna/eternabench.md) | `reactivity`, `reactivity_subset` | Counts of constructs, positions and pair comparisons refer to different units. |

Development panels were used during selection or for diagnostics. The overview reports the selected program or the last complete milestone allowed by each protocol. It does not select a new winner on test scores. We retained informative controls and unfavorable findings. Incomplete runs and candidate histories remain in the original archive.

## Reading the iteration plots

The plots use development scores throughout. Numbers on the curves link each highlighted point to the change recorded for that candidate. The changes were explored during model selection. A score difference between rounds can reflect several changes at once.

- **Array Melt.** Plot all 30 [ridge candidates](../reproducibility/array-melt/v7/A/results.csv) and 46 [energy models](../reproducibility/array-melt/am-mech/evaluation/dev46.csv) on the same 1,315 development hairpins. Exclude the separate unfitted control. The line tracks the lowest MAE observed through each candidate index. The five energy batches contained 10, 10, 10, 10 and 6 candidates. Adjacent indices need not represent successive feedback rounds.
- **MFASS.** Plot the largest AP within each method and batch, including decreases between batches. The [matched study](../reproducibility/mfass/v33/history/candidates.csv) starts from one shared rule, then evaluates three candidates per method in each of ten rounds. The [LOCO study](../reproducibility/mfass/loco/archive/MFASS-R1-REF-DEV.csv) evaluates five per method in each of six rounds. The development results precede the matched test and the 24-fold evaluation. Annotation sources include the [matched study notes](../reproducibility/mfass/v33/history/rules.zh.json), [sequence ensemble ledger](../reproducibility/mfass/loco/models/A26/ledger.csv) and [competition model ledger](../reproducibility/mfass/loco/models/B30/LEDGER.csv).

## External comparisons

- **`historical_point`** refers to [Ke et al., Table 1](https://www.nature.com/articles/s41467-025-60455-4.pdf#page=11), row Array / ΔG₃₇ / MAE. The GNN’s unrounded MAE comes from the [Figure 5 notebook](https://github.com/GreenleafLab/nnn_paper/blob/nnn/01.5_Figure5.ipynb), Git blob `f3b2376cd329174255435f3324ed70b66f4b28a9`. The headline uses `1 − MAE(HL) / MAE(reference)`. We have no paired GNN interval.
- **`matched_rescore`** is BioHL’s AP on 9,275 test rows aligned with [AlphaGenome 1 predictions](https://github.com/google-deepmind/alphagenome_research/blob/9c85e520a8482fcf66a43170c72cd40b8de00c68/colabs/variant_eval_examples.ipynb). The URL identifies the upstream protocol and outputs. The score itself comes from `splice_test`, [Recovered aggregate evaluation](../reproducibility/mfass/v33/archive/final-aggregate.json).
- **`different_cohort`** marks the MFASS CLS and Mul probes from [IsoAlign v1, Table 6](https://arxiv.org/html/2611.00241v1#A2.T6). Values retain the paper’s two-decimal AUPRC. We report pooled AP and trapezoidal AUPRC separately for BioHL. The paper’s 28,972 reported variants and our 27,733 labeled observations cannot be assumed interchangeable.
- **`protein_names_only`** marks medians calculated from the [SPURS source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12830971.1/41467_2025_67609_MOESM4_ESM.xlsx) (79 MB). Use the 28 correlations in rows 2–29 of worksheet `fig2b,c` and the column specified in [references.csv](references.csv). The workbook SHA-256 is `a04e9f64e7cd88043d97ce0b39368d32d3a9f20332d9fac0ea2ce751e24ea102`. The 28 protein names match the BioHL evaluation. Individual substitutions were not aligned.

## Provenance

Git-backed scores come from the [fixed experiment revision](../reproducibility/README.md). The source repository requires separate access. For cloud studies, `checked` means we computed the digest from the original bytes. `reported` means the digest came from the evaluator’s receipt. We checked the displayed aggregate results against the evaluation output. Private unreleased source artifacts stay in their original environment; see the [curated reproducibility release](../reproducibility/README.md) for recovered artifacts and exact limits.

| Cloud study | Available evidence |
|---|---|
| Array Melt energy models | The aggregate score CSV matched its recorded digest. Paired intervals and ablations came from the evaluator’s final report and analysis. |
| MegaScale single mutants | We transcribed the aggregate metrics for 13 methods and the selected paired contrasts. The contrasts retain five decimal places. |
| MFASS chromosome holdout and LOCO | The fixed-environment evaluator reported both pooled AP and pooled trapezoidal AUPRC. The original cross-machine check failed. |

Several experiments recorded a GPT-6.3 Astra Max configuration. Backend routing, session isolation and pretraining exposure were not independently verified. We did not rerun training, open individual test labels or generate new foundation model predictions for this report.

## Offline verification

Use Python 3.9 or later. Only the standard library is required.

```sh
python3 verify.py
```

The verifier checks keys, units, method mappings, paired arithmetic and the [table checksums](SHA256SUMS). It compares the two overviews and the benchmark tables to the stored values, checks local links, verifies the four development ledgers against their archived SHA-256 hashes and regenerates the SVGs in memory. To update the figures on disk, run `python3 figures/draw.py`.

If you have the original Git objects locally, you can also verify each pinned source blob and the original Array Melt split.

```sh
python3 verify.py --source ../biology-heuristic-learning
```

The offline checks do not fetch articles, validate private cloud receipts independently or recalculate predictions.

## 中文复核说明

先按任务找到 `panel`，再用 `method` 查分数。每个方法的原始编号只用于追溯，集中放在[名称对照表](methods.csv)。能量误差单位为 kcal/mol，比例保留为 0 到 1。配对差值一律为左列减右列，区间只反映已选程序在相应抽样单位上的波动。

复核时，先运行 `python3 verify.py` 检查汇总表和图文。若本机还有原始仓库，附加 `--source` 可核对 Git 文件的 SHA-256。来源表中的 `checked` 表示直接计算了哈希，`reported` 表示哈希来自评测回执。本目录的汇总复核不加载逐条标签或预测，也不重新训练或调用基础模型。部分原冻结程序、逐样本分数和数据重建脚本见[可复现材料](../reproducibility/README.md)，独立逐条核验的范围请参照各任务说明。
