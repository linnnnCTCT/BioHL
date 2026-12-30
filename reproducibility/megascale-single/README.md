# MegaScale single substitutions · MS1-v1

[中文说明](README.zh-CN.md) · [Study results](../../results/protein/megascale.md) · [Frozen metrics](evaluation/aggregate.csv) · [DEV history](history/candidates.csv) · [Provenance](evaluation/provenance.json)

This recovery contains the programs selected before the holdout, the original anonymous predictions and the records needed to check the reported results. The task estimates folding stability changes for previously measured single substitutions. There is no sequence design step.

| Sequence model | Frozen source | Parameters | Median protein ρ | Pooled MAE |
|---|---|---|---:|---:|
| A28 · fitted sequence model | [predict.py](models/A/28/predict.py) | [model.json](models/A/28/model.json) | 0.60802 | 0.66871 |
| B28 · stability rules | [predict.py](models/B28/predict.py) | Embedded in source | 0.49147 | 0.73710 |
| C26 · rules with subgroup feedback | [predict.py](models/C26/predict.py) | Embedded in source | 0.49780 | 0.69285 |

The archive includes A00, B00 and C00, plus seven controls. Each of the 13 gzip files in [predictions](predictions) expands byte for byte to the original two-column TEST CSV. The column `ddg` contains a prediction in kcal/mol. Positive values indicate destabilization. The other column is a deterministic opaque record ID from the public WT name and substitution code. It can be joined to the public data. The CSVs contain no observed labels, sequences, structures or participant data.

## Verify without downloading data

From this directory, use Python 3.12.14. The first command only uses the standard library.

```sh
python -B reproduce.py verify
sha256sum -c SHA256SUMS
```

This checks the release hashes, the three selected programs and initial priors, all 90 DEV records, 33 batch feedback digests and 13 original TEST CSVs. Each prediction file must contain exactly the same 28,172 unique IDs and one finite value per record. [The score lock](evaluation/receipts/csv.lock.json) records the original uncompressed hashes. The TEST inputs were frozen separately.

## Recalculate the reported metrics

```sh
python -m pip install -r frozen/requirements.txt
python -B reproduce.py score --fetch
```

This reads only two pinned public objects, the [ThermoMPNN test table](https://github.com/Kuhlman-Lab/ThermoMPNN/blob/370f76ec62bd929f7425e311d8df04a0d094990f/data_all/testing/mega_test.csv) and its [cluster map](https://github.com/Kuhlman-Lab/ThermoMPNN/blob/370f76ec62bd929f7425e311d8df04a0d094990f/dataset_splits/megascale_clusters.tsv). Use `--source-dir DIR` in place of `--fetch` to read the files from a local cache named as in [sources.json](frozen/reports/sources.json). The script verifies the frozen input, label and key hashes before importing the unchanged [scorer](frozen/scorer.py) and [paired bootstrap](frozen/paired.py). It compares all 13 aggregate score records and the 18 primary paired intervals to the historical results within 1e−12. There is no training, inference, model search or new evaluation choice.

## Rebuild the full splits

```sh
python -B reproduce.py full --fetch
```

For a complete local cache, use `python -B reproduce.py full --source-dir DIR`. This runs the original [source verifier](frozen/acquire.py) and [data preparation](frozen/prepare.py), including the independent [RosettaCommons reconciliation](frozen/verify_hf.py). It checks the byte digests of all 12 split files, counts, package digests and label reconciliation. The full preparation requires the pinned ThermoMPNN and RosettaCommons objects, including structure and cross-check inputs. The smaller score command is enough to reproduce the headline metrics. Downloads require normal access and stop on an error.

The recovery tool writes locally under the git-ignored directory `.work/`. It refuses to overwrite an existing `.work/full/` build. Use a clean working copy for a second full build. Keep any reconstructed measurements, source key mappings, local caches and new local outputs outside version control.

| Split | Official rows | WT controls excluded | Measured substitutions | WT proteins | Clusters |
|---|---:|---:|---:|---:|---:|
| FIT | 216,919 | 1,188 | 215,731 | 239 | 123 |
| DEV | 27,481 | 153 | 27,328 | 31 | 18 |
| TEST | 28,312 | 140 | 28,172 | 28 | 21 |

The public non-cross-validation split uses MMseqs2 clustering with a minimum identity setting of 25%. The sets have disjoint WT proteins, clusters, record IDs and observed sequence strings across splits. The setting does not imply an all-pairs identity bound. The key is the WT name plus the measured substitution. Two TEST records share a mutant string in different WT backgrounds. Both contribute. The target is `-float32(ddG_ML)` promoted to float64 with no additional clipping. Scores use average ranks for ties. Median protein ρ equally weights the 28 within-protein Spearman correlations. MAE and RMSE pool rows. The primary intervals resample all proteins within each of 21 clusters together, with 10,000 paired draws and seed 31017. See [counts and membership hashes](frozen/reports/counts.json), [file locks](frozen/reports/sealed.json), [paired results](evaluation/paired.csv) and [all intervals](evaluation/intervals.csv).

## Run the selected programs on existing records

The original entrypoints use only the Python standard library. After the full build, this example uses the measured DEV table. Keep the A28 JSON beside its script.

```sh
python -I -S -B models/A/28/predict.py --input .work/full/private/DEV.csv --output .work/A28_DEV.csv
python -I -S -B models/B28/predict.py --input .work/full/private/DEV.csv --output .work/B28_DEV.csv
python -I -S -B models/C26/predict.py --input .work/full/private/DEV.csv --output .work/C26_DEV.csv
```

The expected DEV digests are in [the original replay receipt](evaluation/receipts/replay.lock.json). Byte equality depends on interpreter, floating-point libraries and row order. The original A28 parameter file is frozen. [A's training source](models/A/train.py) comes from the joint A28–A29 batch, reads the original FIT files and also defines A29 training. It is included for inspection. It is never called during recovery. B and C had no supervised label-fitting stage. The original [sequence controls](frozen/controls.py) and [structure-assisted control](frozen/auxiliary.py) have separate inputs. The MLP reached its fixed 15-epoch limit without convergence.

## History and limits

- [Original study request](history/request.zh.txt) contains the researcher's exact message text. [AUTHOR.md](frozen/AUTHOR.md) and [PROTOCOL.md](frozen/PROTOCOL.md) preserve the instructions and protocol as recorded before the search. Their status statements and examples refer to that earlier stage. Some historical filenames describe the original full workspace.
- Read the original [A trajectory](history/A/trajectory.csv), [B trajectory](history/B/TRAJECTORY.csv) and [C trajectory](history/C/history/trajectory.csv), with the authors' [A review](history/A/REVIEW.md), [B evidence](history/B/EVIDENCE.md) and [C ablations](history/C/ABLATIONS.md). Each arm's `rounds.zip` is a new container of unchanged historical members, with a local hash manifest. Each directory b00–b10 contains the preregistration, candidate source and recorded feedback for its batch. The A packages include training and FIT audit records. C also received predefined group and matched-contrast summaries. The original aggregate evidence does not isolate the effect of feedback.
- Only A could fit FIT labels. All three arms repeatedly received DEV feedback. Selection used the highest unrounded DEV median protein ρ among 30 candidates per arm, including 00. All three maxima were unique. Lower-ranked candidates lost on that rule. A registered hypothesis could miss its threshold and still win the ranking. A16 reached the iteration limit and was retained under its original finite-solution rule. A and B lack separate precise selection timestamps. The receipt history establishes archive availability before TEST. Workspace clocks are not independently certified.
- The original [TEST score receipt](evaluation/receipts/scores.json) and [interval receipt](evaluation/receipts/uncertainty.json) record the completed evaluation. The public comparator [ledger](evaluation/literature.csv) reports historical values only. The SPURS workbook matches 28 WT names, with no confirmed row-level identity. GraphESMStable reported 28 proteins and 28,312 rows. Those figures do not establish equal test membership.
- This recovery added `reproduce.py`, both current READMEs, `SHA256SUMS`, `.gitignore`, the batch and candidate indices, packaging and the filtered [provenance index](evaluation/provenance.json). The A evidence index drops internal storage IDs. Original programs, selected weights, round contents, released evaluation receipts and decompressed prediction bytes retain their recorded digests. The private archive hashes identify the original sources. Each newly packed ZIP has its own digest. Full orchestration transcripts, a separate project-specific Skill file and independent selection timestamps were not recovered. Nonselected fitted model files and row-level DEV predictions are omitted. The textual request and task rules are not a full agent transcript. No agent prompt or Skill was reconstructed.

See the [data credit and transformations](frozen/NOTICE.md). The project uses existing public experimental records. Rebuild them from the credited sources. This directory does not change rights or visibility for the original collections or grant a new license for the researcher's programs.
