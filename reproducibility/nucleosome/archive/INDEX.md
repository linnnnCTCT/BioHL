# Nucleosome — archived original reproducibility material

Source repository revision: `95fb10b57042037abc42383daf4f50d9159b0987` (the original study repository is currently private). This archive preserves user-authored historical program files and aggregate evidence byte-for-byte. The accompanying manifest records Git blob SHA-1 and, for text files, SHA-256. It does not contain source GEO measurements, individual sequences, sample-level residuals, weights or test predictions.

## Four requested evidence classes

| Class | Status | Location / boundary |
|---|---|---|
| Frozen final prediction program + parameters | original_verified for V3/V4 deterministic rules; original_recovered_unverified for V2 fitted model state | `v3/author/score.py` and `v4/author/score.py` contain the actual hard-coded constants and rules; `v2/nucleosome-a/policy.py`, `learn.py`, `features.py` and `rounds/r30.py` are the original A30b training and inference definitions. `v2/nucleosome-b/submission.py`, `candidates.py` and evaluation comparators are original reference implementations. V2 does not store original fitted state; it refits deterministically using the locked development split. Do not mistake the B author selection for the independent evaluation's B-ref readout. |
| Data acquisition and exact membership | original_recovered_unverified (reconstruction code); row manifest not_redistributable | The original `nucleosome/data.py`, each V2 `prepare.py`, data locks, and `v4/evaluation/prepare.py` reconstruct source-pinned GEO GSE13622 / GSM355007 / GPL7641. Chromosome allocation, duplicate and similar-sequence exclusions and block grouping are recorded. `v2/nucleosome-evaluation/prepare.py` uses fixed source revisions and external public sources. The historical full replay also checks source Git history, which is not included as a Git object database here. No individual measurement or sequence is republished. |
| Sample predictions + scorer | original_recovered_unverified (scorer and digests); sample predictions not_redistributable | `v2/nucleosome-evaluation/predict.py`, `readout.py`, `paired.py`, `release.lock.json`; `v4/evaluation/freeze_predictions.py`, `release_once.py`, `paired_results.py`, `predictions.lock.json`. A fresh run can generate local predictions if the exact original source history and source data are available. Historical vectors remain private. |
| Actual prompt/skill and iteration data | original_verified (archived task protocols, journals, plans, candidate code and aggregate trajectories); exact initial session messages and any external skill snapshot missing | `v2/nucleosome-a/PROTOCOL.md`, `JOURNAL.md`, `rounds/`, `logs/`, `ledger.csv`; `v2/nucleosome-b/protocol.md`, `decisions.jsonl`, `records/`, `ledger.csv`; `v4/author/PROTOCOL.md`, `ROUNDS.md`, complete `rounds/`, initial and final rule. These are actual recorded files, not reconstructed prompts. The task protocols reference Weng's work but no exact session prompt/skill artifact was recovered in the source history. |
 
## Run checks

From this directory:

```sh
python3 verify_archive.py
(cd v3/author && python3 -B -m unittest -q test_score)
(cd v4/author && python3 -B -m unittest -q test_score)
```

The latter ran 12/12 and 24/24 tests on the original local checkout. The tested source directories had no differences from the pinned source revision. No new candidate, dataset split, prediction vector or test score was generated. A separate attempt at `v2/nucleosome-evaluation/test_paired.py` was stopped by the read-only selected computer because its original shared module creates a work directory on import. It was not bypassed.

The original full replay instructions are in `v2/nucleosome-evaluation/REPRODUCE.md` and `v4/evaluation/REPRODUCE.md`. They pin both the original Git history and public upstream data, and are retained unchanged. They are **not yet a standalone no-private-repository replay**. The original study reports successful V2 end-to-end replay, but no new end-to-end replay was performed for this transfer. Source data: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13622 . See the original protocols for upstream usage restrictions.
