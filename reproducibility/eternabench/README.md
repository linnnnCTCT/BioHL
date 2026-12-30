# EternaBench · V15 frozen experiment

[BioHL result](../../results/rna/eternabench.md) · [Initial rule](trajectory/rule_00.py) · [Final rule](trajectory/rule_10.py) · [Development history](metadata/rounds.tsv) · [File checksums](SHA256SUMS)

**Research audit.** This snapshot covers the original HL-EB-1M7/1 run. It estimates previously measured, normalized 1M7 SHAPE reactivity on short, nonfunctional model constructs. Reactivity does not uniquely identify the pairing state. Keep these materials out of author sessions. The historical messages below are records of the experiment. They confer no new authority to run it.

**原始 V15 的终评版本是 E0 与 C10。** C11 已完成开发集评分，但未到下一个预定里程碑。C12 超出当时的 240 行限制，未执行。此处保留原始失败和选择记录。没有混入 V15-R 的规则或数据，没有重新训练、选择或评分。逐条样本、标签、预测、反例和密钥仍由原保管端控制。本目录可离线核查代码和证据，无法单独重放完整盲测。

## What can be checked

| Requested material | Files and status |
|---|---|
| Predictors and parameters | [E0](trajectory/rule_00.py) and [C10, called E1 by the scorer](trajectory/rule_10.py) are the exact accepted Python files. Each contains all its numerical constants and implements `predict(s)` with only the standard library. No external weights were used by either rule. [baseline.py](original/baseline.py) records the traditional model and training-only calibrations. Fitted baseline objects were not recovered. |
| Data and split | [28 source locators](original/public/sources.csv), [download code](original/fetch.py), [measurement gate](original/custody.py), [split and panel selection](original/split_gate.py), [materialization](original/partition.py), [allocation lock](original/public/allocation.json), [split digests](original/public/data_commitments.json) and [source audit](original/public/measurement_audit.json) are original files. No third-party dataset or row-level membership file is mirrored. |
| Predictions and scoring | [Projection and direct-response parser](original/interface.py), [rule runner](original/rule_runner.py), [metrics and comparisons](original/metrics.py), [orchestration](original/steward.py) and [DEV baseline digest](original/public/dev_reference_commitment.json) are preserved. The direct answer file is restricted. E0, C10 and baseline test vectors were used in memory in `steward.final`. No independently archived per-item files for those vectors were identified. They have not been reconstructed. |
| Researcher prompts, skill and trajectory | [Original author entry](original/public/E-author.md), [first submission request](original/Q17_E0_submit.txt), [prompt constructor](original/prepare_prompts.py), [direct instructions without inputs](metadata/direct_instructions.txt), [feedback constructor](original/relay_feedback.py), [protocol](original/PROTOCOL.zh.md), [routing amendment](original/Q17_routes.md), and [round files](trajectory/) document the procedure. No standalone project-authored `SKILL.md` was found in the frozen inventory or the local project history. The protocol and templates retain their original roles. |

## How the program was selected

The [signed freeze](original/public/freeze.json) and [genesis](original/public/genesis.json) predate author scoring. The historical protocol describes the status at that time. The rule author received no task examples or labels before E0. Each subsequent submission could make one mechanism change. Five DEV aggregates and up to four matched pairs of measured counterexamples were returned per round. The direct predictor was separate, with one preselected panel and no feedback.

- [rounds.tsv](metadata/rounds.tsv) shows prior acknowledged rows and signed packet bytes at each submission. Its five DEV columns use the original feedback precision. They are derived from the archived aggregate JSON files. `eligible_update` marks a registered revision milestone. E0 was the fixed reference.
- [trajectory/](trajectory/) contains all 12 accepted source files, their author notes and their scalar-only DEV summaries, from E0 through C11. Compare adjacent versions to follow changes. The notes describe the author's hypotheses, including negative results. They do not establish the underlying mechanism.
- Eligible updates were C1, C3, C5, C10, C15, C20, C25 and C30. [C10](evidence/milestone_10.json) was sealed after 80 acknowledged examples and 17,206 signed packet bytes. The last accepted update was C11. [C12](trajectory/rejected_C12/) remains unexecuted text, with 246 physical lines against the original 240-line limit. No repair was admitted. Exposure by closure totaled 96 acknowledged rows and 20,694 packet bytes across 12 deliveries. These counts exclude the surrounding instruction text.
- The scheduled close selected the highest completed milestone, C10. The [receipt subset](evidence/receipts.jsonl) records one terminal pass after selection. On the full test, direction agreement decreased from 59.91% to 59.15% while profile Pearson increased from 0.51401 to 0.52952. The [main results table](../../data/scores.csv) contains the historical rounded comparisons. No score was used here to select an update.

## Original source and split identity

The upstream [EternaBench commit](https://github.com/eternagame/EternaBench/tree/3f68978c357f1158d681df59ee7a9d5b9bd2a4f2) and file hashes identify the source. See the [original study](https://doi.org/10.1038/s41592-022-01605-0). The primary table was Filtered 10Jul2021. Test records additionally had to occur in Test60Filt 25Jan2022. The experimental checks covered 1M7 at 24 °C, background subtraction, the recorded normalization tag, positions, errors and RDAT values. The measured target retained valid nonpositive values. The [original Stanford notice](original/LICENSE.EternaBench) applies to the upstream software and associated documentation. No blanket rights to third-party data or redistribution of this private audit are asserted.

| Split | Original rounds | Constructs | Scored sites |
|---|---|---:|---:|
| Train | 01, 04, 05 | 514 | 32,382 |
| DEV | 08, 09, 12, 16 | 258 | 15,053 |
| Test | 13, 14, 15, 18, 19 | 377 | 18,321 |

The original code uses project-table indices and source-table keys. The split excludes cross-group duplicates, shared backgrounds and similarities at the recorded thresholds. It cannot exclude all possible pretraining overlap. The ordered membership file has SHA-256 `c9a6f9d0361eab7663a6b65a976a0953d26ef851753c02d1c757dfefbf54cbde`. The panel mapping and anonymous packet digests are separate. These are whole-file commitments. Individual identifiers and assignments are withheld.

For an authorized archival comparison, [metadata/commit](metadata/commit) is the original upstream revision file. [tree.28.json](metadata/tree.28.json) is a **derived subset** of public file metadata, matched to all 28 signed source entries. The historical metadata tree covered 98 files. The downloader expected `private/commit`, `private/tree.json`, a `private/source/` directory and the file basenames as arguments. Some archives include out-of-scope records. No upstream files were fetched during this export. The original dependency pins are in [requirements.txt](original/requirements.txt). The historical script order was `fetch.py`, `custody.py`, `split_gate.py`, then `partition.py`. These programs write local products, including files named like the archived locks. Preserve the locks for comparison. The original steward requires complete custody records and an unexpired authorization window. The snapshot does not provide them.

### Matched scoring

Within each block, round, project and template combination, the scorer contrasts constructs at the same position and base. The full test includes 118,431 comparisons. The 16-construct direct panel contains 96 values and 48 contrasts. Observed ties are omitted from direction agreement. Predicted differences within 1e−12 of zero receive half credit. The scorer averages within strata, then gives each eligible stratum equal weight within its block and each block equal weight overall. The three test blocks cover rounds 13–15, 18 and 19. Pooled metrics use individual observations. Paired advantages compare the same blocks and report leave-one-block-out ranges. These ranges are not confidence intervals.

## Offline integrity check

Run from this directory with Python 3.12. The default check needs only the standard library. It parses code as syntax and never imports an original module, downloads data, runs predictors or computes assay scores.

```sh
python3 -B verify_snapshot.py
```

The default check validates [SHA256SUMS](SHA256SUMS), the signed file digests as recorded, the input commitments, the receipt ordering and the round-to-source links. It does not authenticate signatures on its own. An auditor who already holds the original public verification file and `cryptography` can additionally use `--verification-key PATH`. The file must match the precommitted fingerprint. No signing, decryption or verification key is included. Hashes stored together are best checked against a separately trusted commit or receipt.

**Provenance and limits**

- `original/` preserves the selected original file bytes. The export checked 21 entries directly against the 28-entry freeze, plus the freeze and genesis themselves. The omitted entries are the sealed D envelope, verification key, operational handoff, rehearsal code and record, freeze packager and full-bundle verifier. Three post-freeze files were checked against the signed routing amendment. The later intake and relay programs were compared with the local custody Git revision in [provenance.json](metadata/provenance.json). See [first intake](original/q17_text.py) and [round intake](original/receive_round.py).
- `trajectory/` moves original submission files and aggregate DEV summaries without editing their bytes. `evidence/` contains the original C10 seal and 55 complete signed event lines selected from 104. Gaps are intentional. The full chain was verified at export. Only consecutive retained links can be traced directly inside the subset. Signatures establish integrity relative to a key. They cannot independently attest author identity, model tier or physical isolation.
- `metadata/direct_instructions.txt` joins the two literal text fragments before the panel in the original constructor. The full D input, session-specific registration message, direct predictions, DEV counterexamples, restricted mappings, full journal, private terminal report, transport files and platform instructions are omitted. [Provenance](metadata/provenance.json), the freeze and the retained receipts give available byte counts and digests. No secrets or new predictions are supplied.
- The README, metadata views other than `commit`, file checksums, Git attributes and offline checker were prepared for this export. The original signed terminal aggregate was verified locally. All 60 RNA values across the full table and the direct panel matched the base BioHL revision at the reported precision. Independent recomputation from individual observations remains unavailable from this snapshot alone.
