# Array Melt: executable reproducibility materials

This folder covers BioHL's **original-paper-split** Array Melt results: V7 open-ended A30 and constrained rule B29, their label-free controls, and subsequent AM-MECH-v1 mechanism models 41/46 with refitted Rich88. It is not the earlier V5 family-holdout experiment. Test examples are existing published assay records only; no sequence design or model selection is performed.

## 1. Run the complete frozen inference replay

From this folder, with Python 3.12 and the pinned dependencies:

```sh
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python prepare_data.py --cache local-upstream --output local-data
.venv/bin/python replay.py --data local-data --output replay-test --partition test
.venv/bin/python evaluate.py local-data/test_labels.csv predictions/test.csv --table
```

For development replay, substitute `dev` and a new output directory. The scripts download four pinned **original** data files and check SHA-256 before reconstructing the public sample IDs and original labels. They never need private crosswalks, keys, measurement files from this repository, or a model service. The upstream data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); cite Ke et al., [Nature Communications 16, 5572 (2025)](https://doi.org/10.1038/s41467-025-60455-4), [data DOI](https://doi.org/10.5281/zenodo.15299579), [pinned code/data snapshot](https://github.com/GreenleafLab/nnn_paper/tree/3c1a7d86988c4fd040e210496f940f56aae883cc). We supply only manifest IDs, derived predictions, and original analysis code; raw experimental observations remain at the original source. The parameter library is distributed separately via ViennaRNA 2.8.0 under its upstream licence.

Input-only inference can also be run directly using the archived V7 runner or the archived AM-MECH inference entrypoint:

```sh
.venv/bin/python v7/protocol/runner.py v7/A/finalist/submission local-data/test.csv a30.csv
.venv/bin/python v7/protocol/runner.py v7/B/finalist/submission local-data/test.csv b29.csv
.venv/bin/python am-mech/inference.py local-data/test.csv mechanism41.csv --model mechanism
.venv/bin/python am-mech/inference.py local-data/test.csv overall46.csv --model overall
```

The columns passed to all programs are exactly `id,sequence,structure`, with identifiers used only for join. All outputs have `id,dg37`, in kcal/mol. Use a new output filename or directory on each run.

## 2. What was recovered and verified

| Requested item | Status | Material |
|---|---|---|
| Frozen original prediction programs and fitted parameters | original_verified | `v7/A/finalist/submission` (original A30 model, recipe, 12,674-feature coefficients), `v7/B/finalist/submission` (original B29 constants), `am-mech/{inference,models,solve,states}.py`, `am-mech/frozen/` (original 41/46 and eight physical controls). |
| Data reconstruction and precise split | reconstruction_verified | `prepare_data.py`, `data/split.csv.gz`, `data/reconstruction.json`; exact 24,979/1,315/1,438 original members. |
| Per-example predictions and evaluation | original_verified (archived prediction values) / reconstruction_verified (independent replay) | `predictions/archived/{fit,dev,test}` contains formally archived prediction values reindexed by the custodian to public IDs (8/134/14 model columns). `predictions/dev.csv` and `predictions/test.csv` contain separate independent replays; these predictions agree exactly with the corresponding archived per-record values. `evaluate.py` and `replay.py` verify metrics and execution. |
| Actual task prompts and iterative research | original_verified (task documents and source) / original_recovered_unverified (redacted AM prompt) | `v7/protocol/task.md`, `v7/protocol/SKILL.md`, `am-mech/PROMPT.zh.md` (redaction of private attachment ID), the 30-candidate A and B source archives plus original per-candidate decisions, scores and registries, `am-mech/plans/`, `am-mech/history.tsv`, `am-mech/tables/scores.csv`, and the 5 archived source checkpoints. |

All original selected model files are byte-preserved. Original selected source/member hashes are in `ORIGINAL_FILES.tsv`. The original V7 feedback release document and evaluator, AM task kit documentation, and additional custodian-recovered records are indexed separately in `predictions/archived/RECOVERY_FILES.tsv`. Candidate archives contain original source, fit recipes, decisions and metrics, but not every intermediate fitted coefficient vector or private execution log; intermediate fitted assets remain in original author archives. `ORIGINAL_FILES.tsv` paths under `v7/A/versions`, `v7/B/candidates`, and `am-mech/checkpoints` resolve inside each lane's iteration/checkpoint archive; `groups.csv` and `pairs.csv` are gzip-compressed. Each archive is curated, not an unmodified original full author archive. The complete original V7 task/skill artifacts were recovered from the prior package, and the AM-MECH author-level task prompt from its original assignment. Platform system/developer prompts, private IDs, encryption keys, and session exports are intentionally not distributed.

## 3. Verification results

The original public asset hashes matched. The reconstructed original TEST target variance is exactly 1.0995323110511024 (kcal/mol)^2, matching the original endpoint audit. Independent inference using the original fixed assets generated 1,315 DEV predictions for each of seven models, all **9,205 strings exactly equal** to the original DEV archives after matching sequence/structure; no private mapping is released. The original archive references and row counts are in `predictions/dev_original_alignment.json`. A subsequent custodian recovery provided the original complete TEST predictions for all 14 formally scored programs and original DEV/FIT prediction matrices. After public-ID alignment, all 10,066 TEST prediction strings for the seven independently replayed models were exactly equal to the original records (max absolute discrepancy 0.0), as were all 9,205 DEV strings. See `predictions/archived/replay_alignment.json`. The original five reported metrics reproduced to floating-point arithmetic tolerance (rank ties preserved using round-trip CSV parsing). See `predictions/test_metrics.json`, historical `v7/evaluation/blind_metrics.csv`, `am-mech/evaluation/metrics.csv`.

| Frozen model | Replayed test MAE |
|---|---:|
| A prior | 1.4318556185523024 |
| A30 | 0.16909335169819603 |
| B prior | 0.9676406557632532 |
| B29 | 0.6900743333170376 |
| AM-MECH 41 | 0.2536752488781444 |
| AM-MECH 46 | 0.2170722389194467 |
| Rich88 | 0.3267483859653418 |

The formal archived prediction matrices cover 8 FIT controls (24,979 rows each), 134 DEV versions/references (1,315 rows each), and 14 historical TEST programs (1,438 rows each). The numeric text derives from the original files; a custodian reindexed them to public source IDs, then this package recompressed FIT/DEV losslessly. The 2 extra FIT priors and 13 DEV diagnostic columns are clearly separate and lack independently sealed full historical prediction files; the custodian verified their alignment and the diagnostic metrics. No raw experimental measurements or private crosswalk appear in these files. Column source paths and exact archive member hashes are included for traceability.

Re-score all 14 original TEST predictions directly:

```sh
.venv/bin/python evaluate.py local-data/test_labels.csv predictions/archived/test.csv --table
```

The DEV and FIT archive tables are gzip-compatible with this entrypoint. See the custodian verification transcript for the original historical overall, paired and subgroup metric checks. The two original V7 scoring protocols are retained as historical evidence and depend on the original sealed one-use protocol, not portable evaluation entrypoints.

The original GNN point (0.183115, source notebook) is not an independently rerun prediction and is excluded from the per-example table. No original GNN weights or per-example predictions were recovered.

## 4. Training and historical limits

This package is an independently executable **frozen inference** reproduction; it does not claim a fresh run of the LLM's search trajectory or retraining. Original A30 fit code is `v7/A/finalist/train.py` and candidate-specific fit code/recipe is in the source archive. The original fitter expects a directory containing `fit.csv` and `feedback/fit_labels.csv`; the public reconstruction provides both content schemas, but reordering by public IDs can change numerical round-off. The original AM-MECH fitter uses the anonymous author's data/cache manifest and an exact immutable seed kit, so its original `train.py` and `refs/source_manifest.txt` are retained as historical audit evidence, not advertised as a turnkey refit with public IDs. Inference requires only original model code, parameters, Python dependencies, and the public inputs.

The V7 task deliberately restricted B to aggregate feedback and prohibited label fitting; later AM-MECH explicitly permitted FIT-only physically interpretable calibration and active DEV failure analysis. These are distinct protocols. Replayed historical results cannot establish novel-background generalization. The historical TEST split was reused in subsequent assessments. The original experiment records include related backgrounds and repeated development selection; results are descriptive comparisons conditioned on the selected programs.
