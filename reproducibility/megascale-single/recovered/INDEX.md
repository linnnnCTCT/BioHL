# MegaScale single mutants MS1-v1 — recovered frozen artifacts

> **Later recovery:** the original custodian subsequently recovered the actual TEST prediction files, complete split reconstruction and score replay. See the [current task README](../README.md). The table below describes only this earlier Library ZIP subset, not the complete repository.

These are the original source members of the archived A28, B28, C26, independent custodian and TEST audit packages. They were not newly trained. The original package hashes matched the author receipts: A28 `42ccbc07ab8d366f9bc9058606e72c8a5906ed3a1cf12a7c35afe6941a9f7e28`, B28 `b31ae5e6cc20b5cc009d07371768e48e8ba0da9232b2fd3c506d5fb6be020068`, C26 `991c461851c91947a23b20bdf68653ec6aa7490b3403c960d587e3b593533d47`. Original package CRC and member SHA256SUMS checks passed (A28 59, B28 22, C26 52, custodian 32, TEST audit 19). The original TEST aggregate checker passed on the intact archived ZIP, 13 fixed evaluations and 298 interval records, via a read-only ZIP path adapter. Original inference CLI smoke checks (`--help`) passed for all three winners. No fresh biological inference or TEST scoring was run during recovery.

## Four evidence classes

| Class | Status | What is preserved |
|---|---|---|
| Final source and parameters | original_verified | `A28/predict.py` and actual numeric `A28/model.json`; `B28/predict.py` and `C26/predict.py` with their original embedded constants. A00/B00/C00 priors also preserved. |
| Data rebuilding and exact split | original_recovered_unverified for this transfer; original commits, landmarks, and public-source labels | `custodian/acquire.py`, `prepare.py`, `verify_hf.py`, `reports/sources.json`, original `reports/counts.json`, `reports/sealed.json`. The original official 215,731 / 27,328 / 28,172 substitutions and split hashes apply. Local reconstruction creates exact source keys and labels; not rehosted here. Original data is CC BY 4.0; retain attribution in `custodian/NOTICE.md`. |
| Sample prediction and scorer | original_verified for actual DEV vectors only; TEST sample prediction missing | Six DEV files (A28/A00/B28/B00/C26/C00) preserved as lossless gzip, each containing 27,328 opaque public-source-derived ID and score pairs (no raw sequence or measured label). These are **not TEST predictions**. Official TEST scores, prediction digests, aggregate evaluator, intervals and paired arithmetic appear in `test-audit/`; original TEST vectors were not in the recovered audit pack. `custodian/scorer.py` is the original scoring implementation. |
| Actual task prompt, iteration and skill | original_verified for `custodian/AUTHOR.md` (actual user-study author interface), `PROTOCOL.md`, complete A/B/C score trajectories, B00–B29 historical source/preregistration, A batch hypotheses and C preregistration (not every A/C intermediate program) | No separately archived external skill file was identified. No system/developer prompt or private platform log is copied. |

## Verification and replay

```sh
python3 verify_recovered.py
# Run only on existing measured benchmark records; do not search or optimize new variants.
python -m pip install -r custodian/requirements.txt
(cd custodian && python acquire.py --fetch && python prepare.py)
# Use the original frozen model for the held-out retrospective records:
python A28/predict.py --input custodian/private/TEST.csv --output A28.replay.csv
(cd custodian && python -c "from pathlib import Path; from scorer import score; import json; print(json.dumps(score(Path('../A28.replay.csv'), split='TEST'), indent=2))")
```

Analogous B28/C26 commands use their own frozen `predict.py` and the same original TEST records; they need no model.json. The original data constructor produces private input / source-key / label files and verifies expected source bytes; run in a disposable authorized environment. Do not commit generated private inputs/labels. The `scorer.py` CLI defaults to DEV; invoke its recorded `score(..., split='TEST')` API explicitly for a replay. These commands are offered as a documented local replay path and were not run against new TEST data during artifact recovery.

Original DEV predictions can be restored at their original names in a disposable checkout using e.g. `gzip -dc A28/pred.csv.gz > A28/pred.csv`. `RECOVERED.tsv` records each original member digest and stored digest. Five files contain redacted Library IDs or private working paths; their `redacted` entries are explicitly marked. As a result, copied original ZIP `SHA256SUMS` receipts are **not** expected to pass unmodified on this curated Git directory. Use `verify_recovered.py` for the curated manifest instead. The original package receipts were checked against intact ZIPs first; no raw measurements, source protein sequences, account identifiers, credentials or test-row predictions were copied. 
