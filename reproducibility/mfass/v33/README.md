# MFASS V33 · frozen A29 release

This directory covers the chromosome holdout in the [BioHL MFASS report](../../../results/dna/mfass.md). **Only A29 was evaluated on TEST**, once. Its average precision (AP) was **0.374051** on 9,275 records with 381 positives. The archived AlphaGenome 1 output on the same rows scored **0.471729**. The paired difference was **−0.097678** with a 95% group bootstrap interval of **[−0.143536, −0.052789]**. No other arm has a V33 TEST estimate.

## Start with the release files

Run these commands in this directory. The integrity check uses the Python standard library. It does not download data.

```sh
python3 -B replay.py check
```

The reconstruction was checked on Linux with CPython 3.12.14. Use a clean environment and a source cache **outside** the release directory. For offline use, place the three exact upstream files in that cache under the names in [sources.json](data/sources.json) and skip the fetch command. Check the upstream terms before downloading. Only the fetch command requests data. It verifies length and SHA-256 and does not overwrite an existing file.

```sh
python3 -m venv "$HOME/.venvs/mfass-v33"
. "$HOME/.venvs/mfass-v33/bin/activate"
python3 -m pip install -r requirements.txt
CACHE="$HOME/.cache/mfass-v33"
python3 -B replay.py fetch --cache "$CACHE"
python3 -B replay.py reconstruct --cache "$CACHE"
python3 -B replay.py audit --cache "$CACHE"
python3 -B replay.py dev --cache "$CACHE"
```

| Entry point | What it checks |
|---|---|
| `check` | File digests, frozen program and model bytes, split IDs, the two original score tables and the development ledger |
| `reconstruct` | Author eligibility, one-to-one public join, complete split order, public-ID FIT field digest and connected groups |
| `audit` | AP from both archived A29 score tables, the matched historical comparator and the paired interval. Calls only the original pure metric functions and cross-checks AP with scikit-learn. |
| `dev` | Runs the unmodified A29 entry point in a temporary workspace on reconstructed, unlabeled DEV. Compares every ID and score string with the original DEV output. |
| `edges` | Optional exhaustive reconstruction of the six similarity links with the archived C++17 implementation. Requires a `c++` compiler with OpenMP. |

For the optional check run `python3 -B replay.py edges --cache "$CACHE"`. Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` for single-threaded numeric libraries. The historical edge program specifies its own parallelism. No release command runs TEST inference, performs model selection or invokes the formal scoring transaction. Arithmetic on existing outputs leaves the original consumption record unchanged.

## Original bytes and public identifiers

- [a29/](a29/) contains all 15 original Python files, both dependency lists and both frozen parameter files from the final A29 archive. The inference entry point is [predict.py](a29/predict.py). It reads [A11.json.gz](a29/A11.json.gz) and [model.json.gz](a29/model.json.gz). Its [prior.py](a29/prior.py) is byte-identical to the P00 entry point.
- [Archive provenance](archive/provenance.json) records the original bundle, member, input, prediction, selection, consumption and aggregate digests. [final-aggregate.json](archive/final-aggregate.json) is the original aggregate file. [score.py](archive/score.py) is the unchanged historical scorer, including its single-use interface. This release only imports its AP and paired bootstrap functions. The original custody inputs, private IDs and transaction state are excluded.
- [A29_TEST.csv](data/A29_TEST.csv) and [A29_DEV.csv](data/A29_DEV.csv) come from the **original prediction files**. Both historical runs for each split agreed byte for byte. The public CSV uses the author's public `id` instead of the custodian's randomly assigned identifier. The score strings and row order are unchanged. Reversing the ID mapping in custody reproduced the complete original TSV bytes and hashes. The deterministic DEV replay creates no replacement scores.
- [splits.csv](data/splits.csv) lists only public author IDs and split membership in original within-split order. Join on the complete `id` in KosuriLab's pinned `snv_data_clean.txt`. IDs are unique across the 27,504 records. No local assay table, biological sequence, individual target or third-party prediction column is distributed.

## Population, lineage and scoring

[Chong et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6599603/) measured reporter exon inclusion. We use [KosuriLab commit 9a8e4f2](https://github.com/KosuriLab/MFASS/tree/9a8e4f27106be52aeb11acad27f95f5cded663a8). Take mutant rows with paired reference inclusion of at least 0.50 and finite v2 change. Check the mean of the two replicate differences against the recorded change. A difference of −0.50 or less marks a positive. The eligible author cohort has 27,733 observations and 1,050 positives. A negative only means the measured decrease did not reach this cutoff. The endpoint does not establish normal splicing or clinical safety.

The [AlphaGenome publication](https://www.nature.com/articles/s41586-025-10014-0) provides the second population. Match the official Feather file's variant key one to one using chromosome, GRCh38 one-based position, reference allele and alternate allele from the author table. The join has 1,040 positives, no label conflicts and excludes 229 author-only observations, including 10 positives. The [official notebook](https://github.com/google-deepmind/alphagenome_research/blob/9c85e520a8482fcf66a43170c72cd40b8de00c68/colabs/variant_eval_examples.ipynb) covers all 27,504 shared rows. Its overall AP of 0.512440 has a different denominator from the holdout.

The split follows the supervised chromosome assignment in the [AlphaGenome supplement, pages 31–33](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-025-10014-0/MediaObjects/41586_2025_10014_MOESM1_ESM.pdf#page=31). Chong et al. did not supply this three-way split. The [auxiliary source index](data/audit_sources.json) pins documents and count files used in the historical audit. The three primary files suffice for the checks above.

| Split | Official subset | Chromosomes | Records | Positives | Exon backgrounds |
|---|---|---|---:|---:|---:|
| FIT | train | 1, 4, 7, 8, 10, 13, 15 | 8,565 | 301 | 659 |
| DEV | valid | 2, 5, 11, 14, 17, 20, 22, X | 9,664 | 358 | 776 |
| TEST | test | 3, 6, 9, 12, 16, 18, 19, 21 | 9,275 | 381 | 735 |

The reconstruction uses the assay-oriented `nat_seq` and `original_seq` fields. Position is zero-based. The exon begins after the strand-appropriate intron and ends at an exclusive coordinate. After the join in author order, each split uses the original pandas permutation with seed 21030. A29 uses no row identifier as a predictive feature.

AP merges tied scores at a common threshold and weights precision by recall increments. The historical comparator uses the official composite output without rerunning AlphaGenome. For uncertainty, link backgrounds by known gene ID, shared nonempty name or one of the [six public exon pairs](data/similar_exons.csv) derived in the original audit. The [original comparison code](archive/overlap.cpp) checked both orientations for edit distance at most 34 over 170 bases or at least 40 consecutive shared positions. Components are ordered by their smallest public exon ID. The historical scorer samples the 526 TEST components with replacement, using the same draws for both sides, PCG64 seed 20261230 and 10,000 draws. It reports the 2.5th and 97.5th percentiles. There were zero invalid draws.

One similar pair spans DEV and TEST, involving 8 and 23 observations. No records were removed for similarity. Public exposure, missing gene annotations, possible prior model exposure and selection on reused DEV limit independence. The interval concerns these fixed models and records. It does not cover the uncertainty in the development process.

## Candidate history and limitations

The [ledger](history/candidates.csv) covers P00 and all 90 candidates. [Rules](history/rules.zh.json) preserves first-party technical excerpts in Chinese, with the recorded C-arm diagnostic checks. [Batch digests](history/batches.csv) connect 30 registrations to 30 feedback files. [Task excerpts](history/task-excerpts.md) quote recovered technical text from the original shared task and role briefs. Complete author chats, per-turn messages and a separate skill file were unavailable. These excerpts do not reconstruct missing conversations.

Each arm received P00 and evaluated 30 candidates in ten batches. A could fit on FIT and received overall DEV AP. B received overall AP. C also received the three fixed partition APs and within-background ordering concordance, with ties worth half. Blank diagnostics indicate unavailable feedback. Each arm's unique maximum used unrounded overall DEV AP. The coordinator designated A29 alone for the formal comparison before TEST. Ledger ranks and disposition strings summarize this recorded rule. They do not represent additional author explanations. The comparison field names the declared control or controls, with multiple entries separated by a vertical bar.

| Program | DEV AP | Role |
|---|---:|---|
| P00 | 0.355618 | Common zero-label prior |
| A29 | 0.414506 | Sole formal candidate |
| B28 | 0.381420 | Development only |
| C26 | 0.378304 | Development only |

Relative to C24, C26 gained 0.000614 overall while upstream AP fell 0.008857 and within-background concordance stayed at 0.857973 across 4,992 pairs. Its joint local expectation failed. Repeated DEV feedback and one author trajectory per arm do not support causal attribution to the feedback type or cross-arm generalization claims.

### Fitting archive

[incumbent.py](a29/incumbent.py) and [train.py](a29/train.py) are the original FIT entry points. The original input contained random custody IDs. [foundation.py](a29/foundation.py) checks that complete input's SHA-256. The public-ID reconstruction verifies every substantive field against a separate digest. It cannot reproduce the original random IDs. The historical trainer retains its original file check. A fresh training run requires that separately held FIT artifact. Frozen inference and the archive audit need no private material.

The following recorded invocations describe the original authorized FIT rebuild from the A29 source directory. The files in the two output directories were independently matched to the frozen parameters. An older A11 out-of-fold diagnostic cache did not reproduce byte for byte. Its registered aggregate checks matched, and inference never used the cache.

```text
python incumbent.py --fit FIT-labeled.tsv --out base --versions A11
python train.py --fit FIT-labeled.tsv --out rebuilt --versions A28 A29 A30
```

The release includes the supplied A29 implementation and parameter bytes, original first-party aggregate and score values, and newly written reconstruction and integrity tooling. It does not redistribute the original author or AlphaGenome datasets, upstream software, individual labels or private handoff documents.
