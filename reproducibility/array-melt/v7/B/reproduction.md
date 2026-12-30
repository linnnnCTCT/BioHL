# Private reproduction and audit

All numerical work used CPython 3.12.14 on Linux 6.18.64 x86-64 with glibc 2.41. The model needs Python's standard library only. The archive procedure used Git 2.56.1, GNU Bash 5.2.37, coreutils 9.7 and zlib 1.3.2. The approved package was expanded with libarchive 3.7.4, using a non-echoing input channel. No network data access was used beyond authorized private Library transfers.

## Source boundary

The coordinator's original Stage 0 root is called PRIOR here. Its immutable source ZIP has 583523 bytes and SHA-256 c9d28cfad814064697bbe88708ff9e13cc9b6f2002893e86db11431cbc321aa4. The Stage 1 ZIP was selected by exact private Library ID libfile_6d0c5c5ee7948191b61ca75b249b36e5. The verified 1148582-byte digest was 41274d298fdad6265abd24551b31effdb1c493c0037fdfccb52609fd0320cc60. The release was expanded only to the feedback subdirectory of PRIOR. The original input package and all supplied evaluator files remained unchanged. The check and scoring programs alone handled individual labels. Scientific analysis was limited to aggregate dev metrics. The reference was reproduced and scored before registration of 01.

## Checks from the delivery root

In a fresh extraction, set PRIOR to the absolute path of the coordinator's authorized unpacked prior. The first three commands need only the delivery. The Python test additionally requires the original unlabeled inputs, runner and sealer. It does not import the evaluator. It writes temporary files only.

```sh
sha256sum -c --quiet ARCHIVE.SHA256
sha256sum -c --quiet audit/models.sha256
sha256sum -c --quiet audit/predictions.sha256
python -B tests/verify.py "$PRIOR"
```

The test verifies exact source regeneration from each preregistered change, the chronology recorded in each event, sealed file hashes, equality of the frozen selection and all full dev exports, and bitwise consistency on recorded fit examples. It tests repeated, reordered and rekeyed input, and loads each source alone in an isolated Python process. All fit inputs are checked for finite outputs. A separate calculation in decimal arithmetic checks the winner without importing its implementation. The control's original tests are preserved for use in their original Stage 0 layout.

To check history in a private, fresh directory, use a local clone of audit/history.bundle and run python -B tests/history.py inside the clone. This is a history check only. No external repository is involved.

## Commands from the coordinator's authorized prior root

For an independently authorized replay only, set RUN to the absolute path of this extraction. The following is a description of the supplied command interface. Use a new empty output directory OUT outside the extraction, with a separate path for every file. The original data and feedback packages must be available to the independent evaluator. The evaluator and selector print aggregate results only. The Stage 1 researcher has already finished selection and has no further evaluation step.

```sh
cd "$PRIOR"
sha256sum -c --quiet "$RUN/audit/supplied-tools.sha256"
python -B feedback/check_feedback.py
python -B runner.py "$RUN/reference/00/submission" dev.csv "$OUT/control.csv"
cmp "$OUT/control.csv" "$RUN/reference/00/predictions.csv"
python -B feedback/evaluate.py dev "$OUT/control.csv"
for i in $(seq -w 1 30)
do
    d="$RUN/candidates/$i"
    python -B runner.py "$d/submission" dev.csv "$OUT/$i.csv"
    cmp "$OUT/$i.csv" "$d/dev.csv"
    python -B seal.py "$d/submission" | cmp "$d/seal.sha256" -
    python -B feedback/evaluate.py dev "$OUT/$i.csv"
done
python -B feedback/select_final.py "$RUN/candidates" > "$OUT/ranking.json"
cmp "$OUT/ranking.json" "$RUN/ranking.json"
```

The historical recorder study.py was used from the separate stage1B working directory with its sibling stage0B as the prior. It consumes a specific human-authored proposal or decision. It neither proposes nor tunes any model. Do not rerun the recorder against the frozen delivery. Event files contain the exact per-trial commands, evaluated hashes and commit IDs. Step 23 in the resource log includes the original control check, replay, byte comparison, single control evaluation and its archival commit. Step 44 includes selection and freezing. Step 46 is the unscored technical suite.

## Resource accounting

One sequential command stream used CPU affinity 0 and 1, numerical thread limits of one, no GPU and an address-space limit of 8 GiB per process. Observed process RSS was far below the cap. RSS is the observed single-process high water mark, not the sum of parent and child peaks. The resource log combines user and system CPU for each recorder and its reaped children. Per-candidate event times are nested within this total and must not be counted again. They cover source preparation, checks, the prescore commit, prediction, sealing and evaluation through metric return. The overall command log includes recording costs and later checks.

The measured Stage 0 consumption was 8.340503 CPU seconds. Stage 1 steps 19 onward use the same running counter. An additional 0.446 CPU seconds covers workspace setup, materialization and secure extraction, including the empty-input attempt. Minor launcher, preflight and final logging overhead is outside the process measurements. The recorded archive snapshot stops before the final bundling command. The private handoff also reports bundling and local verification. No estimate of developer wall time or connector-side CPU is charged as local numerical CPU.

Step 50 was a packaging-only check. It classified the annotated frozen-stage1 tag as a file path, so it stopped before creating a ZIP. The corrected check verifies the tag object type and scans its text separately. No model, prediction or score changed.
