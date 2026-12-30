# RNA EternaBench V15 — archived original evidence

> **Later recovery:** see the [current original custodian package](../README.md) for the actual recovered predictors, data gate and scorer. This older inventory concerns only the initial Git snapshot.

The original source revision `95fb10b57042037abc42383daf4f50d9159b0987` contains only `v15/README.md`; its bytes and Git blob digest are preserved here. This is the completed original V15, **not** the later stopped V15-R.

| Class | Status | Boundary |
|---|---|---|
| Final prediction program + parameters | missing in this snapshot | E0, E1 C10, D original predictor not in Git source; custodian recovery requested. |
| Data construction + precise membership | original_recovered_unverified for source and aggregate counts; row mapping missing/restricted | [EternaBench pinned upstream](https://github.com/eternagame/EternaBench/tree/3f68978c357f1158d681df59ee7a9d5b9bd2a4f2). Original TRAIN/DEV/TEST 514/258/377 constructs; no row-level role manifest in this snapshot. |
| Test predictions + scorer | missing in this snapshot; individual record outputs restricted | Results and endpoints are recorded in the original README. The direct prediction method was evaluated on its fixed small panel only. |
| Prompt/skill and iteration | missing as original full artifact | Original README records actual candidate history up to C11 and C12 rejection, C10 locked before test, feedback exposure and 240-line constraint. No fabricated trajectory. |

`python3 verify_archive.py` verifies byte-identical transfer only. A recovery request was sent to original custodian. Earlier V15-R could not inspect old original private assets because the original runtime was unavailable; that was not evidence of data loss. No new test was opened.
