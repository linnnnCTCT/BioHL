# Plant protein SS3 V14 — independently signed recovered evaluation

> **Later recovery:** the [current custodian package](../README.md) now includes exact data processing sources, fitted original controls, archived role prompts and round summaries; E0/E15 remain sealed under original plaintext restrictions. This earlier aggregate ZIP recovery remains intact.

Byte-identical source members from the aggregate-only signed original V14 audit package, plus the original study-authored E-task brief (not the platform's system instructions). The original audit ZIP SHA-256 was `91820d3578176fbc078c8fc94c16369871cccde7edd8e2e50f7b7ecef66de568`. Its 14 member digests and Ed25519 manifest signature were independently verified; the original `verify_final.py` passed the signed file chain, M15 technical stop, paired population counts, confusion tables and aggregate identities via a read-only ZIP path adapter.

| Class | Status | Boundary |
|---|---|---|
| Final E0/E15 program/parameters | missing | The original author channel used encrypted submissions; no readable frozen program was present in recovered audit or author brief. We did not try to decrypt restricted records. |
| Data construction/split | original_verified for prereg and locked aggregate membership hashes; individual membership not_redistributable | `audit/PREREG.md`, `audit/release.json`, `gold-lock.json`, `cross-lock.json`, `baseline-lock.json`. Exact filter criteria are included; original row identifiers/labels/sequence mapping remains private. |
| Sample predictions/scoring | original_verified for scorer, aggregate verifier and prediction commitments; sample vectors not_redistributable | `audit/score.py`, `audit/verify_final.py`, `audit/forecasts-commitment.json` and aggregate scores. |
| Actual task brief and trajectory | original_verified for `author/E-brief.md`, original prereg, committed milestones, selection and stop records | No full candidate source/skill archive exported. The M15 checkpoint and C16 failure are preserved. |

```sh
python3 verify_recovered.py
(cd audit && python3 verify_final.py)
```
The second command needs `cryptography`. It can independently verify signed aggregate records, not regenerate the biological prediction. No private-channel implementation, decryption keys, source sample, row predictions or true labels were included.
