# MegaScale double-mutant cycles · V6-S1

[BioHL result](../../results/protein/megascale.md#double-mutant-epistasis) · [File inventory](evidence/file-index.csv) · [Access limits](evidence/withheld.csv) · [62 development records](evidence/iterations.csv) · [Frozen versions](evidence/frozen.json)

This directory supports a **partial audit** of the original study. It preserves the issued instructions, scoring and data-processing source that can be shared, the original aggregate results, and commitments to the inputs and frozen outputs. Recreating the exact cohort or rerunning the predictors requires restricted material.

S1 asks about held-out sites and site pairs on **previously measured reference backgrounds**. The stricter [family split](original/report2/original_audit.md) failed and remains on hold. No result here establishes performance on new protein families or in an independent experiment. This directory covers only the double-mutant task. It does not address the separate BioHL single-mutant benchmark.

## What can be checked

| Request | Checkable here | Remaining gap |
|---|---|---|
| Frozen inference and parameters | [A lock](original/authors/A1/lock.json), [B lock](original/authors/B1/selection.json), [program, artifact and output hashes](evidence/frozen.json) | The [original release record](archive/v6/reproduce.md) reserves prediction programs and estimated artifacts. No separate redistribution clearance for the restricted submissions was documented. A1 has a fitted file. B1 has an empty artifact directory and constants in its restricted source. |
| Source data and membership | [Release hashes](archive/v6/sources.csv), [download and processing code](original/scripts/), [allocation excerpts](excerpts/), [split commitments](original/report2/assignment.json) | The reviewed eligibility list, join tables, secret allocation material, row identifiers, input and label files remain in custody. Public dataset splits cannot recover this allocation. |
| Per-record output and scoring | [Development scorer](original/local2/zero/evaluate.py), [numeric scoring](archive/v6/score_numeric.py), [blind scoring driver](original/evaluation/score_all.py), [aggregate results](archive/v6/tables/), [whole-file commitments](evidence/withheld.csv) | Row-level predictions and errors are private. The original authors' submission ZIPs carried checksums in place of private prediction files. Long-term retention of every author's original row file cannot be established from the receipts. |
| Instructions, skill and trials | [Issued task](original/local2/zero/task.md), [API](original/local2/zero/API.md), [issued skill](original/local2/zero/explore-policy/SKILL.md), [author records](original/authors/), [trial index](evidence/iterations.csv) | The eligible archive does not contain a verified verbatim transcript of every phase-specific message. Full counterexample logs, private mappings, platform instructions and access material are excluded. |

## Frozen result and denominator

The original [evaluation plan](original/evaluation/before_scoring.md) allowed only the two priors and two frozen finals onto the hidden batch. The numbers below are transcribed from [metrics.csv](archive/v6/tables/metrics.csv), using the full panel and outcome `I`. The [paired results](archive/v6/tables/paired.csv) include uncertainty grouped by reference and by structural cluster.

| Archive ID | Version | I MAE in kcal/mol | Within-block Spearman |
|---|---|---:|---:|
| A0 | A prior, trial 00 | 0.945359 | 0.307643 |
| A1 | Fitted interaction model, trial 29 | 0.843280 | 0.312989 |
| B0 | B prior, trial 00 | 1.025256 | 0.252343 |
| B1 | Competition rules, trial 30 | 0.846022 | 0.351703 |

Both final models missed the prespecified criteria. For example, [direction counts](archive/v6/tables/counts.csv) show that B1 gave a positive interaction for every test cycle. The test included 195 negative interactions resolved with concordant signs by both readouts. A1 identified 46 and B1 identified none. The readouts share assay assumptions.

For an observed variant, `D = G(variant) − G(reference)` for unfolding free energy. A positive value means greater stability. The nonadditive interaction is `I = D(double) − D(single 1) − D(single 2)`. Prediction uses three separately predicted changes. The oracle using measured singles appears only in evaluation. Scores average observations within a site pair, site pairs within each reference, and then references with equal weight. The four measurements in a cycle can also contribute to other cycles.

| Split | References with doubles | Site components | Pair blocks | Single records | Complete cycles |
|---|---:|---:|---:|---:|---:|
| Fit | 35 | 40 | 52 | 7,541 | 10,173 |
| Development | 27 | 30 | 49 | 1,189 | 11,110 |
| Hidden | 28 | 32 | 56 | 1,225 | 11,454 |

Fit also contains singles on all 48 reference backgrounds. The 12,679 hidden predictions per program cover 1,225 singles and 11,454 doubles. A total of 1,201 distinct singles enter those cycles. The 28 references represent 17 structural and annotation clusters. See [S1 registration](archive/v6/prereg-S1.md) for the unit of assignment and the [original readout checks](original/report2/reliability.json). The [gate receipt](original/report2/gate.json) predates author runs.

## Reading the archive

**Originals.** Files in [original/](original/) retain the archived bytes. The [earlier recovery index](archive/INDEX.md) describes the contents of the previous transfer. This supplement records additional material identified by the original custodian. Custodial files match snapshot `7e00a18e3136f3b30abccb5d6466fb72f1dbbd20` in the study's own Git history. That identifier belongs to the original custody repository. The [V6 publication](archive/v6/README.md) has its own history. Author records match their original submission ZIPs and internal seals. Relative paths in those historical documents refer to their original environments. All 32 files in the pre-existing [V6 archive](archive/v6/) match the custody ZIP and remain unchanged. Its website and figures are preserved there. Restricted dependencies remain in custody.

**Who saw which instructions.** The five documents and tools in [local2/zero](original/local2/zero/) match the original no-label distribution manifest. [A's source receipt](original/authors/A0/audit/source.sha256) and [B's freeze receipt](original/authors/B0/freeze.md) independently identify the same task, API, skill, evaluation file and two input file hashes. The format example contains placeholders. The [custodian prompt](archive/v6/prompt.md) is a later summary. The [A](original/authors/A0/audit/prompt.md) and [B](original/authors/B0/prompt.md) prompt files and their skills are each author's own rewrites. The two `next-skill.md` documents were recorded at the end. The project adapted the [Weng workflow](https://trinkle23897.github.io/beating-neural-nets/#zh-appendix-prompts) for these measured observations.

**Trial history.** Each arm scored its separately sealed prior once and 30 new candidates once each. The phase-specific instructions counted trial 00 separately. [A's index](original/authors/A1/rounds.md) and [B's index](original/authors/B1/evidence/table.md) include failures. [A's scores](original/authors/A1/scores.csv), [B's scores](original/authors/B1/evidence/scoreboard.csv) and [the original aggregate table](archive/v6/tables/development.csv) retain the different reporting precisions. The official calculation, author diagnostics and numerical sensitivity analyses have different conventions near zero. See [audit](archive/v6/audit.md) for scope and [sensitivity](archive/v6/tables/sensitivity.csv) for the effect. Historical UTC values come from the original records.

**Excerpts.** The [line extracts](excerpts/) preserve contiguous bytes. Full original hashes and line ranges are in [file-index.csv](evidence/file-index.csv). The three data and graph scripts contain reference identifiers or private allocation setup. A's freeze extracts omit further implementation details. B's report table is also available in its original standalone file. The extracts remain incomplete and are for inspection only.

**New records for this recovery.** The four derived research records under `evidence/` are a projection of the source manifest, a status ledger, a freeze summary and the chronological trial index. The latter joins the original trial numbers to author titles, comparisons, registration and result receipts, decision excerpts and prior file-level replay records. The leader is the one recorded at the time. A's first control lacks a separate plan digest. The two controls have no parent in the index. Blank correlation means undefined. These files, this guide, the inventory and the checksum list were created for this recovery. The inventory marks pre-existing V6 files as `existing` and additions as `new`. It excludes itself and `SHA256SUMS`. The checksums cover the inventory and all of its entries. The recovery used the existing selection and inference records.

## Sources and processing boundaries

[Tsuboyama, Dauparas, Chen et al., Nature (2023)](https://doi.org/10.1038/s41586-023-06328-6) and [RosettaCommons/MegaScale at the archived revision](https://huggingface.co/datasets/RosettaCommons/MegaScale/tree/f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508) are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The study screened provenance, linked and deduplicated measurements, excluded censored and low-quality cells, grouped sites, constructed complete observed cycles, anonymized inputs and aggregated scores. The [protocol](archive/v6/protocol.md) describes structural provenance, conditions and limitations. No third-party data files, model weights or external software are bundled. This archive grants no new rights to restricted materials.

1. [fetch.py](original/scripts/fetch.py) used the upstream file metadata at `raw/hf.json`. Its default covers four source collections. The additional `dataset3_single` collection accounts for the remaining five shards. The [metadata projection](evidence/hf-snapshot-projection.json) retains the revision, paths, lengths and LFS digests for all 11 files, totaling 1,261,040,671 bytes. The [archived inventory](original/report/manifest.json) has the original metadata digest. The upstream `test` file name refers to that release's split.
2. [structures.py](original/scripts/structures.py), the audit excerpts and [group.py](original/scripts/group.py) describe provenance and grouping. [cells.py](original/scripts/cells.py) checks already measured substitutions and constructs complete cycles, using a private, reviewed list. The alphabet literals in the validation code are sets of allowed characters. The allocation excerpts show the component rules. No unreviewed replacement roster or alternate seed is supplied.
3. [assignment.json](original/report2/assignment.json) contains the three committed table hashes and cross-set checks. [verified.json](original/report2/verified.json) records historical author-package checks. [score_s1.py](original/scripts2/score_s1.py), [the two author wrappers](original/authors/), and the final driver need original private inputs or local modules. The blind-release module is withheld. The archived [reproduction notes](archive/v6/reproduce.md) describe the historical full public ZIP. Its commands assume that package layout.

## Offline verification

From this directory, check the file hashes, then use the original numerical self-test with the packages in [requirements.txt](archive/v6/requirements.txt).

```sh
sha256sum -c SHA256SUMS
python3 -I -B archive/v6/score_numeric.py
```

The self-test uses artificial numbers only. It checks cycle algebra, interval bounds, nested weights, direction conventions and paired bootstrap. `archive/v6/verify_summary.py` is included as historical source. It sorts the development scores, so it was left unexecuted during recovery. The recovery did not download measurements, open hidden observations, train a model or evaluate a candidate. Hashes allow a later holder to compare exact files. They do not prove continued possession of private rows or supply an external timestamp.

## 中文说明

这份材料可核对正式下发的共同任务、评分方式、两组共 62 次开发记录及冻结版本。原跨家族门禁失败的结论不变。S1 仅验证在已测参考背景上留出新位置及位置对的表现。A 组第 29 轮、B 组第 30 轮沿用原锁定记录，两组均未达到预注册的机制判据。

[文件清单](evidence/file-index.csv)区分原件、逐字摘录和本次整理的索引。[受限清单](evidence/withheld.csv)记录未复制的材料与可用的整文件校验值。原预测程序、拟合工件、逐条预测、实测标签、筛选名单、映射和分配密钥继续受限。两位作者的提示词改写件及保管方摘要均保留原文件身份。档案没有可核实的分阶段完整逐字会话。此次仅核验既有回执并运行合成数值自检，无法从本目录独立重建每条真实预测。
