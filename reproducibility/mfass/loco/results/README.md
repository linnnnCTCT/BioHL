# Fixed-seed replay results

**These are new scores from the archived programs.** The original private matrices, original directional scores and original fitted estimators were unavailable. Retained historical evidence consists of the [aggregate table](../archive/MFASS-R1-REF.csv), the historical source and [lock digests](../provenance/original-receipts.json). A matching summary does not establish row-by-row or bitwise identity with the unavailable originals.

## Audit status

The original Intel Xeon Platinum 8573C authors used SkylakeX OpenBLAS and AVX-512. The original AMD EPYC 7763 custodian used Haswell OpenBLAS and AVX2. Both finalists matched their own author replay but failed cross-machine DEV byte checks. A26's reference-minus-author AP shift was +0.000165092, with mean-score Spearman 0.998849416 below the one-time minimum 0.999. The conservative follow-up gave 0.998628537. B30's rank order and AP were unchanged despite a maximum absolute difference of approximately 1.67 × 10⁻¹⁶. The separate same-host diagnostic implicated numerical amplification in A26's tree branch. It could not isolate the first Intel/AMD divergence.

R1 remains unscored. The separate R1-REF table compares the frozen programs on the original custodian runtime. This release replay used an AMD EPYC 9V74 with the same pinned Python dependencies and one fixed Haswell/AVX2 dispatch target. The CPU model differs. No model, seed or runtime was chosen by its replay scores.

## What was rerun

The [new builder](../rebuild.py) checked 27,733 records, including 1,050 positives. Both FIT and DEV archives were byte-identical to the two original author kits. The H membership matched its frozen source-line digest. We refitted A26 and B30 on 20,388 development records for the joint holdout, wrote both methods' predictions for 7,345 H rows, and locked [the H replay file](H-replay.csv) before running the 24 complementary training folds for each method. The [LOCO replay file](LOCO-replay.csv) has one out-of-fold row per eligible record. The H-LOCO subset uses those same LOCO rows. Scores are final directional means, in full round-trip floating-point precision.

| Scope | Readout | Program | Historical R1-REF AP | New replay AP | Replay minus historical |
|---|---|---|---:|---:|---:|
| H | native | A26 | 0.394124415 | 0.394124415 | +0 |
| H | native | B30 | 0.352614069 | 0.352614069 | +0 |
| H | common | A26 | 0.234097086 | 0.234097086 | +0 |
| H | common | B30 | 0.223834676 | 0.223834676 | +0 |
| LOCO | native | A26 | 0.380179270 | 0.380179270 | +0 |
| LOCO | native | B30 | 0.320787218 | 0.320787218 | +0 |
| LOCO | common | A26 | 0.223027922 | 0.223027922 | +0 |
| LOCO | common | B30 | 0.197036848 | 0.197036848 | +0 |
| H-LOCO | native | A26 | 0.398875764 | 0.398875764 | +0 |
| H-LOCO | native | B30 | 0.350372651 | 0.350372651 | +0 |
| H-LOCO | common | A26 | 0.238569727 | 0.238569727 | +0 |
| H-LOCO | common | B30 | 0.232357510 | 0.232357510 | +0 |

Across the 12 program-level pooled AP comparisons, the maximum absolute difference is 0. Across [all 112 comparisons](comparison.csv), 112 values matched the original numerical values exactly and the maximum absolute difference is 0. This is descriptive verification, with no new acceptance rule.

[Replay receipt](replay.json) · [Verification commands](../README.md) · [Source and split provenance](../provenance/)
