# Independent supplementary checks

These two utilities were newly written during release preparation. They are **not the archived model programs or original evaluators**. They do not create sequences, fit models or select candidates.

## R1 row membership

The published upstream MFASS v2 table is not copied into this repository. Download its exact pinned version yourself:

- [KosuriLab MFASS: processed_data/snv/snv_data_clean.txt, commit 9a8e4f2](https://github.com/KosuriLab/MFASS/blob/9a8e4f27106be52aeb11acad27f95f5cded663a8/processed_data/snv/snv_data_clean.txt)
- Expected SHA-256: `a637ca0e307e66ff48811ec7efa22b9ce453bc7883b04f0cacb867f7283132d8`.

```sh
python3 reproducibility/mfass/verify_loco_membership.py --self-test
python3 reproducibility/mfass/verify_loco_membership.py --source /path/to/snv_data_clean.txt > local_membership.csv
```

The utility applies the documented original R1 inclusion rule from the historical custodian audit. It requires all 27,733 records, 1,050 positives, exact chromosome counts, split counts, and all four historical SHA-256 digests of ascending physical source-line numbers. It exports only public-source line references, chromosome and split. It does not export the label or create input arrays. It is **not** a substitute for the original frozen manifest, and does not establish exact membership of the separate V33 protocol.

## Predictions

```sh
python3 reproducibility/mfass/score_predictions.py --self-test
python3 reproducibility/mfass/score_predictions.py --labels local_labels.csv --predictions local_predictions.csv --group-column chromosome
```

The label CSV must have columns `row_id,label,chromosome` if group metrics are requested. Prediction CSV columns are `row_id,score`, with unique matching IDs and higher score meaning higher estimated impairment. Each score must be finite. The scorer independently computes tied-score block AP and trapezoidal integration, both pooled and by groups (macro and sample-weighted mean excluding only groups without positives). No labels or original predictions are bundled by these two utilities.

## Validation status

Both utilities' self-tests ran successfully using Python 3, with only standard-library dependencies. They cover predicates, label conflicts, split counts, line hashing, AP, tied scores, integration, zero-positive groups and complete ID coverage. The 41 MB upstream table and the original row-level prediction artifacts were not materialized in this independent utility test; no historical metrics are claimed to be rerun here.
