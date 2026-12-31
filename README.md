# BioHL: Heuristic Learning for Biology

BioHL explores whether frontier language models can turn their implicit understanding of biological data into executable algorithms and testable mechanistic models. We use GPT-6.3 Astra on seven DNA, RNA and protein benchmarks. The project builds on [Jiayi Weng’s Heuristic Learning](https://trinkle23897.github.io/learning-beyond-gradients/); [life.zip](https://github.com/Open-SSI/life.zip) is concurrent work on compact biological predictors.

[中文](README.zh-CN.md) · [Why BioHL?](#why-biohl) · [HL strategies](#two-strategies-for-heuristic-learning) · [Seven tasks](#benchmarks) · [Reproducibility](reproducibility/README.md)

## Why BioHL?

We train neural networks to learn biological patterns, then spend considerable effort interpreting what they have learned. Why not ask AI to express those patterns directly?

As raw biological data such as DNA and protein sequences enter the training of some frontier language models, HL offers a way to probe what they may have learned: write a program, revise it against experimental measurements, and evaluate the frozen program on held-out data. Our goal is to understand when explicit models can match neural predictors and when they can generate falsifiable mechanistic hypotheses.

## Two strategies for heuristic learning

| | A · Open-ended HL | B · Mechanism-driven HL |
|---|---|---|
| Astra’s task | Write a program that predicts as accurately as possible. | Propose a biological or physical hypothesis and express it as equations. |
| Methods | Feature engineering, statistical learning and other non-neural numerical methods. | Interpretable models, energy functions and dynamical equations. |
| Parameter fitting | Allowed on training data. | Allowed when each term and parameter has a mechanistic interpretation. |
| Feedback | Inspect training data, development scores and errors to improve predictions. | Use the same evidence to test and revise the hypothesis. |
| Deliverable | A standalone predictor. | A standalone model with interpretable terms and falsifiable predictions. |

Some earlier experiments imposed tighter rules. For example, the first Array Melt rule study allowed revisions from aggregate feedback but prohibited fitting to labels. The later stem models fit energy terms to measurements. [Method names and original experiment IDs](data/methods.csv)

![BioHL workflow and two representative matched-test results](figures/biohl-overview-en.svg)

## Benchmarks

Selected held-out results. Historical rule studies had different feedback and fitting constraints, documented on the task pages; column B includes earlier mechanistic/rule searches. — indicates no formal test score. Bold denotes the best displayed point estimate within a row, not statistical significance. Structure-assisted controls receive additional input. Energy MAEs are in kcal/mol.

| Domain | Benchmark and task | Evaluation set | Metric | A · Open-ended HL | B · Mechanism/rule HL | Reference |
|---|---|---:|---|---|---|---|
| DNA | [Array Melt · ΔG₃₇ regression](results/dna/array-melt.md) | 1,438 hairpins | MAE ↓ | **0.1691**<br>Ridge regression | 0.2171<br>Stem context model | 0.1831<br>Archived GNN<br>0.3267<br>Rich refit |
| DNA | [MFASS · splice disruption](results/dna/mfass.md) | 9,275 variants | AP ↑ | 0.3741<br>Fitted splice classifier | — | **0.4717**<br>Matched AlphaGenome 1 |
| DNA | [GSM355007 · nucleosome enrichment](results/dna/nucleosome.md) | 2,407 oligos | Spearman ρ ↑ | **0.4538**<br>Regression ensemble | 0.3807<br>Revised physical rule (separate search) | 0.4490<br>Same-feature ridge |
| Protein | [MegaScale · single-mutant ΔΔG](results/protein/megascale.md) | 28 proteins | Median Spearman ρ ↑ | 0.6080<br>Fitted sequence predictor | 0.4915<br>Stability rules | 0.5504<br>Sequence-only trees<br>**0.6501**<br>Structure-assisted trees |
| Protein | [MegaScale · double-mutant epistasis](results/protein/megascale.md#double-mutant-epistasis) | 11,454 cycles | Interaction MAE ↓ | 0.8433<br>Fitted interaction model | 0.8460<br>Competition rules | **0.6854**<br>Separate trees<br>0.7508<br>Training median |
| Protein | [Plant secondary structure · 3 states](results/protein/secondary-structure.md) | 28 chains | Mean chain Q3 ↑ | — | 62.00%<br>Revised structure rules | **64.80%**<br>CNN<br>62.76%<br>Initial structure rules |
| RNA | [EternaBench · chemical reactivity](results/rna/eternabench.md) | 377 constructs | Pairwise agreement ↑ | — | 59.15%<br>Revised reactivity rules | **59.91%**<br>Initial reactivity rules<br>58.83%<br>Calibrated EternaFold B |

The nucleosome and single-mutant gains over comparable simple controls have intervals spanning zero. RNA rules rank pairs better before revision, whereas calibrated EternaFold has lower profile MAE. Double-mutant interactions and whole-chain secondary structure remain challenging. [All scores](data/scores.csv) · [Paired intervals](data/paired.csv)

For single mutants, we calculated median Spearman ρ from the [SPURS source data](https://www.nature.com/articles/s41467-025-67609-4#Fig2). The medians were 0.45595 for ESM, 0.69940 for FT-ESM and 0.82655 for SPURS. The 28 protein names match. The paper counts 28,312 observations and BioHL scores 28,172 after excluding wild-type controls. SPURS also uses structure. [Protein evaluation details](results/protein/megascale.md)

## Array Melt · DNA hairpin folding free energy

Given a DNA sequence and its secondary structure, predict the folding free energy at 37 °C (ΔG₃₇). We kept [Ke et al.’s original split](https://github.com/GreenleafLab/nnn_paper/tree/3c1a7d86988c4fd040e210496f940f56aae883cc) of 24,979 training, 1,315 development and 1,438 test hairpins.

**Open-ended HL.** Ridge regression on sequence and structure features reached a mean absolute error of **0.1691 kcal/mol**, **7.66% below** the supervised GNN’s [0.1831](https://github.com/GreenleafLab/nnn_paper/blob/nnn/01.5_Figure5.ipynb). Both scores use raw MAE on the corrected target. [Evaluation details](results/dna/array-melt.md).

![Array Melt development MAE by iteration. Ridge regression improved from 0.5306 to 0.1795 over 30 candidates. The energy models improved from 0.3174 to 0.2251 over 46 candidates.](figures/array-melt-iterations-en.svg)

Each point is one candidate evaluated on the same 1,315 development hairpins. Lines track the lowest MAE so far. The [ridge search](reproducibility/array-melt/v7/A/results.csv) reached **0.1824** at iteration 20 by widening the context around stem defects. The last ten iterations brought it to **0.1795**. The [energy search](reproducibility/array-melt/am-mech/evaluation/dev46.csv) tested 46 candidates in five batches. Each panel uses its own scale and numbers candidates in submission order.

**Which changes reduced error?** On the development set, replacing 15 coarse counts with 12,674 sequence and structure features cut MAE from 0.5306 to 0.1916 under the same regularized linear fit. Predicting enthalpy and melting temperature, as the GNN also did, brought it to 0.1799. Choosing the enthalpy representation by local structure yielded 0.1795. [See all nine ridge comparisons.](results/dna/array-melt.md#development-comparisons)

**Mechanism-driven HL: refining a physical model.** The stem asymmetry model compares the free and loop ends of a hairpin stem. The stem context model also accounts for the paired stretches flanking a defect. Both allow the measured energy to level off when folding is weak. The stem context model’s test MAE of **0.2171** was about **38% lower** than the Rich model’s 0.35 in [Table 1](https://www.nature.com/articles/s41467-025-60455-4.pdf#page=11), though still above the GNN’s.

We also refitted a Rich baseline locally. Against this **Rich refit**, the stem context model reduced MAE by **33.6%**. The paired difference was −0.1097 kcal/mol (95% interval −0.1292 to −0.0918). Astra proposed candidate corrections for stem asymmetry, the pairing environment around defects, and nonlinear response under weak folding. These are testable mechanistic hypotheses, not established new physical laws.

We matched test hairpins by category and secondary structure, then required identical base composition and flanking scaffolds. Within 182 groups, the ridge predictor ranked pairs correctly 83.8% of the time on average, up from 55.1% for the initial rule. The test set contains category–structure combinations represented in training. [Matched-pair analysis](results/dna/array-melt.md#what-the-matched-pairs-show).

## MFASS · Splicing variant effect prediction

![MFASS development AP by feedback round. The classifier reached 0.4145 in ten rounds. In the separate LOCO study, the sequence ensemble reached 0.3236 and the competition model 0.2595 in six rounds.](figures/mfass-iterations-en.svg)

Each point shows the highest development average precision (AP) **within a single feedback round**. In the [matched study](reproducibility/mfass/v33/history/candidates.csv), the classifier improved from the shared starting rule’s **0.3556** at round 0 to **0.4145** at round 10. In the [LOCO study](reproducibility/mfass/loco/archive/MFASS-R1-REF-DEV.csv), the sequence ensemble reached **0.3205** in round 5 when it combined shallow trees with logistic regression. The panels use different development sets and scales. The table below reports AUPRC on held-out chromosomes.

**Matched test.** On 9,275 variants with 381 measured losses of exon inclusion, the fitted splice classifier scored **0.3741** AP. [Archived AlphaGenome 1 predictions](https://github.com/google-deepmind/alphagenome_research/blob/9c85e520a8482fcf66a43170c72cd40b8de00c68/colabs/variant_eval_examples.ipynb) scored **0.4717** when evaluated on those same rows. The [paired difference](data/paired.csv) was −0.0977 AP (95% interval −0.1435 to −0.0528).

**Leave-one-chromosome-out (LOCO).** We evaluated both HL strategies over 24 folds and pooled all 27,733 predictions. The table compares the results with [IsoAlign, Table 6](https://arxiv.org/html/2611.00241v1#A2.T6).

| Model | AUPRC ↑ |
|---|---:|
| *BioHL native predictors (27,733 variants)* | |
| Open-ended HL | **0.3796** |
| Mechanism-driven HL | 0.3203 |
| *IsoAlign CLS probes (28,972 variants)* | |
| DNABERT-2 | 0.05 |
| Caduceus-PS | 0.13 |
| NTv3-650M | 0.08 |
| Evo2-1B-base | 0.16 |
| Evo2-7B-base | 0.13 |
| NTv2-500M | 0.05 |
| NTv2-500M + DP-JEPA (CLIP) | 0.18 |
| AlphaGenome | 0.32 |
| AlphaGenome + DP-JEPA (CLIP) | **0.36** |

HL scores use the native predictors and trapezoidal AUPRC; pretrained model scores use IsoAlign's CLS logistic probes (difference between reference and variant sequence embeddings). Bold marks the best score within each study. BioHL reports pooled AUPRC in a fixed environment for 27,733 variants (1,050 positives; 1,239 without usable v2 labels excluded), including 18 development-exposed chromosomes. IsoAlign reports 28,972 variants; these are different sample sets and readouts, not a cross-study ranking. [Six-chromosome holdout, AP, alternative readouts and scoring details](results/dna/mfass.md)

## Relation to Weng’s HL and life.zip

[Jiayi Weng’s Heuristic Learning](https://trinkle23897.github.io/learning-beyond-gradients/) describes how an agent improves a program through feedback. His [experiments](https://trinkle23897.github.io/beating-neural-nets/) include ImageNet and Go. BioHL applies this process to experimental measurements. Matched comparisons test whether an equation still predicts the direction of a change when the surrounding structure stays the same.

[life.zip](https://github.com/Open-SSI/life.zip) measures how many bytes five single-expression NumPy predictors need, including weights. Its protein and tissue predictors use neural distillation. BioHL evaluates non-neural programs by prediction error, ranking and matched comparisons. The two projects use different benchmarks.

## Reproducibility and verification

Run `python3 verify.py` to validate the [aggregate scores](data/scores.csv), [paired intervals](data/paired.csv), [published references](data/references.csv), both READMEs and figures offline. This checks reported materials rather than rerunning every predictor. See the [per-task reproducibility entry points](reproducibility/README.md) for frozen-model replays, source-pinned reconstruction, original prompts, skills and iteration histories.

Array Melt replayed 19,271 historical prediction values exactly; MFASS R1-REF reproduced 112 aggregate metrics; the MegaScale single-mutant TEST vectors were independently rescored. The artifact inventory documents coverage and unavailable materials for each benchmark. [Licence status](LICENSE_STATUS.md).
