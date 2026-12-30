# MegaScale double-mutant V6-S1 — archived original reproducibility material

> **Later recovery:** see the [current original custodian audit](../README.md) for permissible original source-acquisition, scoring code, task and iteration records. Both original author packages were located and their seals were verified (454 A and 355 B manifest members), but prediction programs, model parameters and other restricted original contents were withheld under the original archive's access terms. Their whole-file commitments are available in [the access ledger](../evidence/withheld.csv). This older inventory concerns only the initial Git snapshot.

The `v6/` and `v8/` directories are byte-identical source snapshots from revision `95fb10b57042037abc42383daf4f50d9159b0987` of the private original study repository. They include original scientific protocols, task prompt, study-authored `explore-policy/SKILL.md`, development trajectory, test aggregates, numeric scoring code and separate paper-alignment analysis. V6's test is held-out positions on familiar backgrounds, not independent novel-family validation.

| Class | Status | Evidence |
|---|---|---|
| Final programs/parameters | missing in this archive; custodian recovery requested | `v6/reproduce.md` explicitly identifies programs and fitted artifacts as restricted; no final predictor is present here. No recreated model is claimed. |
| Data construction/precise membership | original_verified for source and aggregate commitments; individual role mapping not_redistributable | `v6/sources.csv`, `prereg-S1.md`, protocol, and `v8/tables/source_hashes.csv`; historical frozen role counts 10,173 / 11,110 / 11,454 cycles. Original custodian verified assignment summary hash `c62adca1d658e6868b2980bd21c99e4c10ee0b0a694f5ec59d537bc4192e788b`. An aggregate assignment hash is not a row-level membership manifest. |
| Sample predictions/scorer | original_verified for numeric/aggregate scoring; individual test outputs not_redistributable in original archive | `v6/score_numeric.py`, `verify_summary.py`, `tables/metrics.csv`, `tables/paired.csv`; `v8/verify.py` and alignment tables. |
| Original prompt/skill and trajectory | original_verified for actual original files | `v6/prompt.md`, `v6/explore-policy/SKILL.md`, `v6/tables/development.csv`, preregistration and audit. Individual agent messages/complete candidate code not included. |

Run:
```sh
python3 verify_archive.py
(cd v6 && python3 -B score_numeric.py && python3 -B verify_summary.py)
(cd v8 && python3 -B verify.py)
```
Original scoring self-tests and summary checks passed during this transfer, and V8 publication hashes/counts/original-I/paired/additive summary checks passed. The tested directories had no diff from the pinned source revision. These commands validate published aggregate evidence and numeric definitions, not a new sample-level prediction run. See `v6/reproduce.md` for precise original boundaries. The custodian was asked to recover other legally transferable user-owned originals separately.
