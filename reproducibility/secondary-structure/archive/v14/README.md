# V14 — Direct reasoning and explicit secondary-structure rules

The original preregistered study on existing green-plant protein structures terminated at C16 because the author's private execution environment reset before a sealed receipt was confirmed. No retry or environment change occurred. The original protocol authorized one evaluation of the last completed milestone E15; no development-based reselection or repeat testing occurred.

## Full locked test (28 chains, 18 groups, 7,942 scored residues)

| Method | Protein-equal Q3 % | Protein-equal macro-F1 % | Residue Q3 % | Residue macro-F1 % |
|---|---:|---:|---:|---:|
| E0, zero-label rule | 62.76 | 54.91 | 63.08 | 60.01 |
| E15 | 62.00 | 55.22 | 62.00 | 59.62 |
| All-C baseline | 38.69 | 18.50 | 39.42 | 18.85 |
| Residue identity-only | 50.44 | 43.73 | 51.15 | 46.95 |
| Information statistic | 62.12 | 54.20 | 62.73 | 59.26 |
| Logistic regression | 63.01 | 55.54 | 63.66 | 60.43 |
| Three-seed CNN | 64.80 | 57.08 | 65.70 | 62.59 |

Primary E15 minus E0 Q3 −0.76 percentage points, group-paired 95% interval [−2.21,+0.98], 4/1/13 group wins/ties/losses. E0 exceeded residue-identity-only by 12.32 pp (95% interval [+9.75,+14.65]); location-dependent signal beyond residue composition was present, but feedback did not improve held-out overall Q3. Twelve of fifteen local directional hypotheses had development support; that did not transfer to overall test improvement.

## Prespecified same nine-chain panel (2,330 positions)

| Method | Protein-equal Q3 % | Protein-equal macro-F1 % | Residue Q3 % |
|---|---:|---:|---:|
| Direct D | 67.29 | 57.21 | 66.39 |
| E0 | 60.96 | 54.68 | 62.15 |
| E15 | 60.89 | 55.00 | 61.76 |
| CNN | 63.30 | 55.57 | 63.65 |

D−E0 Q3 +6.33pp (95% interval −2.27 to +17.72); D−E15 +6.40pp (−2.07 to +18.09). These comparisons are exploratory and imprecise.

## Feedback and limitations

120 cases (2,025 context residues) were available across C1–C15 with signed return; the author self-reported zero individual examples viewed. That actual exposure is not independently attested. C16 provided eight additional available cases (130 context residues) but submission was unconfirmed and excluded. Procedural signatures establish integrity, not account-level isolation or underlying model identity. No novel mechanism, causal raw-sequence pretraining attribution, or general D superiority is established. No individual sequences, labels, predictions, rules or credentials are published.
