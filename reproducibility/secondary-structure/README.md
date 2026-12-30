# V14 · Plant protein secondary structure

This folder preserves the evidence behind the [BioHL result](../../results/protein/secondary-structure.md) for 130 existing green-plant X-ray structures. It supports an offline audit of original code, fitted controls, the prespecified split, feedback and the single recorded blind evaluation. Access to the private records and sealed author programs is still required for full replay.

**原件与缺口**　这里保留了实验者实际发给两名作者的任务说明、数据处理与评测源码、五项对照及其原始参数，以及从 E0 到 E-15 的验收和开发反馈记录。E 规则源码和说明受到原私密收发约定的明文限制，保留原摘要和审核记录。逐条输入、样本映射、标签、反例及预测留在保管端。原项目历史中未找到自建的 `SKILL.md` 或完整逐轮对话。下方校验只读取归档证据，无需样本或联网。

This recovery supplements the [earlier source inventory](archive/INDEX.md) and [signed audit recovery](recovered/INDEX.md). The 15 files in `recovered/audit/` and `recovered/author/E-brief.md` match the corresponding original bytes. Both earlier directories are unchanged.

Read the [original preregistration](original/PREREG.md), [pre-dispatch report](evidence/REPORT.md) and [final report in Chinese](evidence/HL-Q3-V14-report.md). These documents describe the original roles and time limits. The experiment is closed.

## What the records show

| Comparison | Data | Protein Q3 | Protein macro-F1 |
|---|---|---:|---:|
| E0, first zero-label rule | 28 test chains | 62.76% | 54.91% |
| E-15, last valid milestone | 28 test chains | 62.00% | 55.22% |
| E-15 minus E0 | 18 paired test groups | −0.76 pp | +0.32 pp |

The primary Q3 difference has a group-bootstrap 95% interval of −2.21 to +0.98 percentage points. Fifteen rounds of DEV feedback did not improve that endpoint. D made one direct response on a fixed nine-chain subset. Its protein Q3 was 67.29% there. [The final aggregate](evidence/HL-Q3-V14-aggregate.json) gives the same-panel comparisons, the five matched controls, aggregate error counts and eligible test strata. The panel was deliberately stratified. Its result cannot be extrapolated to all 28 chains.

## Check this copy

From this directory, use Python 3.12. The default check needs only the standard library.

```sh
python3 -I -B verify_recovery.py
```

The recovery checker reads [SHA256SUMS](SHA256SUMS), parses archived Python as syntax, checks the weight archive and compares locks, cohort sizes, milestones and feedback totals. It never imports the archived predictors, trains a model, accesses individual observations or scores predictions. Local hashes detect changes relative to this copy. To verify all 13 detached signatures with the `cryptography` package, use the original signed release envelope already in this repository. Its SHA-256 is pinned in the checker.

```sh
python3 -I -B verify_recovery.py --audit-release recovered/audit/release.json
```

For a separate source of trust, an auditor holding the original aggregate ZIP can instead use the following command.

```sh
python3 -I -B verify_recovery.py --audit-zip /path/to/HL-Q3-V14-audit.zip
```

Either original aggregate ZIP below supplies the same public verification key. The checker requires the exact ZIP digest, verifies all 13 Ed25519 signatures and reconstructs the signed envelope hashes in memory. The new files contain no keys or audit ZIPs.

| Original archive | SHA-256 |
|---|---|
| HL-Q3-20261230-audit.zip | `e88782a7f4473675efa7ece2d3965ad14f53c94550c205b50b9c35cf2cf31a4e` |
| HL-Q3-V14-audit.zip | `91820d3578176fbc078c8fc94c16369871cccde7edd8e2e50f7b7ecef66de568` |

## Which files are original

- [Original-file inventory](evidence/original-files.json) records the 22 complete, byte-identical files and their evidence. The custody repository was at `4eacc3ade144a343b6c193a606932bf04abd0ec7`. Its commit identifiers refer to that separate archive. The pre-dispatch scripts match the signed [release](evidence/release.json). The two reports describe different phases.
- The 13 JSON records listed in [signatures.json](evidence/signatures.json) contain the original canonical signed bodies, with signatures stored separately. References to JSON files in [release.json](evidence/release.json) and [manifest.json](evidence/manifest.json) use the original envelope sizes and hashes. The two manifests also name original package members intentionally absent from this copy.
- [Evaluation excerpts](evaluation/) are byte-exact functions from the final prediction, scoring and aggregate verification scripts. The range indexes give inclusive line numbers and both source and excerpt hashes. The files depend on the original custody process. The full prediction wrapper contains private session bindings. The complete [aggregate verifier](recovered/audit/verify_final.py) is available in the earlier recovery.
- [Round history](trajectory/rounds.csv) and [feedback summary](trajectory/dev-feedback.json) are recovery-time projections of signed admissions, DEV receipts and delivery records. The review column reproduces the custodian's recorded assessment. The original author notes remain sealed. The aggregate commitments alone cannot authenticate every field extracted from a private receipt.
- This guide, [source notes](SOURCES.md), recovery checker, checksum list, file inventory, range indexes, signature index and ignore/checkout settings were created for this recovery. [Environment inventory](environment-at-recovery.txt) describes the surviving environment when inspected. An original dependency lock was unavailable.

## Programs and parameters

| Asset | Availability and evidence |
|---|---|
| E0 | 3,179 bytes, 96 lines. Program SHA-256 `68d0c3983caacf5b1988fb940b3675376a6be085e1ca0984bd91e7bf502824b6` |
| E1, fixed at E-15 | 6,720 bytes, 162 lines. Program SHA-256 `7e0d831a15a9530091c3e3dbad43cef78c65d051079543df69f961b3a56e622f` |
| D | A direct response with no executable program. The reply stays private. [Selection](evidence/selection.json) binds the original receipt and panel. |
| Five controls | [Original predictor and fit functions](original/baselines.py), [TRAIN-only weights](weights/train-weights.npz) and [training receipt](evidence/baseline-lock.json). The archive has 41 finite floating-point arrays and 341,146 bytes. |
| Individual outputs | Withheld under the [preregistration](original/PREREG.md). See the [joint predictions digest](evidence/forecasts-commitment.json), [one-use lock](evidence/attempt.json) and [aggregate results](evidence/HL-Q3-V14-aggregate.json). |

The [E transport supplement](prompts/E-private.md) limits plaintext code and notes to the original author and authorized custody processes. E0 through E-15, including their internal constants, were left sealed. No replacement rules or estimated parameters were made. The original [worker](original/worker.py) checks and runs admitted code, and [custody.py](original/custody.py) defines the pre-dispatch feedback logic. Neither contains an E rule.

The fitted controls used 80 training chains, 19,668 scorable positions and zero external weights. In `baselines.py`, `simple` uses `cnt`, `prior`, `info`, `W` and `b` for the constant C, residue-only, 17-position information and penalized multinomial logistic controls. `cnn` combines three networks from `net_{k}_{j}`, with k from 0 to 2 and j from 0 to 11. The saved seeds are 7301, 7302 and 7303. The weight SHA-256 is `b2975f8fd029261fbac12a56d107b833507ba31fff34c350bbe57258f8a2d06c`.

These are historical sources. The `baselines.py` command-line entry **starts training**. Its `predict_frozen` function expects private custody files and signatures. The data and custody command-line entry points can download, sign or create local records. Only the recovery checker is needed for this audit.

## Actual instructions and feedback

The original role packages contain the [D brief](prompts/D-brief.md), [E brief](prompts/E-brief.md) and [V14 private submission supplement](prompts/E-private.md). The supplement superseded the E brief's original file-transfer directions. The [coordinator handoff](prompts/handoff.md) includes dispatch templates. This is the archived experimenter text. A complete per-turn transcript and a custom project skill were not found in the tracked history. No system prompts are included.

Stage 0 is E0. Feedback packet n relates to stage n−1. Each accepted revision had a prospective directional check on the same DEV set. Twelve of 15 checks were supported. They are descriptive, and do not establish improvement on unseen proteins. [M15](evidence/M15.json) binds the admissions and completed milestones 0, 1, 3, 6, 10 and 15.

Packets 1–15 made 120 counterexamples available, covering 2,025 context residues. The author reported viewing zero individual cases. Actual viewing could not be independently verified. Packet 16 had eight more prepared examples, with no confirmed signed return. The private terminal reset during submission. [The stop record](evidence/stop.json) consumes the slot and records no retry. E-16 was never admitted or scored. [Selection](evidence/selection.json) fixed the last valid milestone before the sole blind evaluation. No candidate was selected on test results.
