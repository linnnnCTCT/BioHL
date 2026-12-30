# V15: Existing RNA reactivity — direct prediction vs executable zero-label rule vs mechanism feedback

**Status: locked final evaluation complete.** D, E0 and E1 (C10) were frozen prior to the test. Participants worked in independent new sessions with no inherited context; account-level isolation and model backend attestation are not independently verified. Only verified benign nonfunctional existing constructs were analyzed. The target is measured chemical reactivity, not a definitive pairing state. Source: [EternaBench](https://github.com/eternagame/EternaBench/tree/3f68978c357f1158d681df59ee7a9d5b9bd2a4f2), [paper](https://www.nature.com/articles/s41592-022-01605-0).

## Fixed common panel (16 constructs, 96 positions, 48 comparisons)

| Method | Matched direction | Difference MAE | Curve MAE | Curve Pearson |
|---|---:|---:|---:|---:|
| D: direct | 51.85% | .35271 | .30924 | .76940 |
| E0: zero-label rule | 67.59% | .34377 | .28700 | .78417 |
| E1 (C10): feedback | 60.19% | .34408 | .28450 | .78320 |
| HGB | 50.93% | .38320 | .32344 | .82572 |
| EternaFold B original | 59.72% | .35794 | .31581 | .69453 |
| EternaFold B calibrated | 58.80% | .35764 | .30990 | .72069 |
| Vienna 2 original | 51.85% | .35732 | .32482 | .68744 |
| Vienna 2 calibrated | 52.31% | .35220 | .29528 | .67732 |

E0 minus D direction +15.74 percentage points, leave-one-group range +6.94 to +23.61. E1 minus D +8.33 pp, range −4.17 to +20.83. Only three conservative experimental groups. Under predeclared measurement-uncertainty filtering, 29 comparisons and two groups remained; D 68.19%, E0 65.56%, E1 62.78%, reversing the ranking. These are sensitive descriptive comparisons, not confidence intervals.

## Full test (377 constructs, 18,321 positions, 118,431 comparisons)

| Method | Matched direction | Difference MAE | Curve MAE | Curve Pearson | Mean bias |
|---|---:|---:|---:|---:|---:|
| E0 | 59.91% | .44624 | .37295 | .51401 | −.17077 |
| E1 C10 | 59.15% | .45925 | .37816 | .52952 | +.00004 |
| HGB | 56.51% | .44743 | .38599 | .51021 | −.16905 |
| EternaFold B original | 58.48% | .44587 | .35711 | .55637 | −.00201 |
| EternaFold B calibrated | 58.83% | .43628 | .34741 | .55713 | −.11656 |
| Vienna 2 original | 56.36% | .47711 | .40022 | .49663 | −.09810 |
| Vienna 2 calibrated | 56.73% | .44526 | .36060 | .51215 | −.10126 |

Fixed zero-difference MAE .44227 beats both E0 and E1 on that metric. E1 versus E0 direction −0.75 pp, leave-one-group range −1.13 to −0.35; 1/3 groups improved. E0 versus calibrated EternaFold +1.08 pp direction (leave-one-group range +0.09 to +2.74), but loses in both absolute error endpoints. Full-test uncertainty screen retains 83,906 comparisons and all three groups; E0 direction 64.18%, E1 62.86%. Feedback reduces mean bias while worsening test direction and absolute errors. Direct D was only evaluated on the fixed small panel.

## Protocol

- Train/DEV/TEST: 514/258/377 constructs. D independent direct, E0 no-label rules, E1 feedback from own prior. E0–C11 had one DEV evaluation each. C12 was rejected before scoring: 246 lines exceeded the preregistered 240-line cap; no correction or re-submission authorized. C10 was the last valid preregistered milestone and selected before test. E1 received 80 distinct DEV observations before C10; 96 in total including the failed candidate.
- Audit: all baseline replayed DEV errors matched; single locked test invocation succeeded. Independent D registration and procedural blinding, but no independent signer attestation for D nor technical account-level isolation.

**Conclusion:** a zero-label rule was competitively directional on this sample, but fixed panel rankings depended on the uncertainty filter. Ten rounds of mechanism feedback did not yield a stable gain in real held-out local contrast or absolute error. No novel biological mechanism or causal attribution to raw-sequence pretraining established. The public record intentionally excludes source code, individual sequence records, measurements, predictions and credentials.
