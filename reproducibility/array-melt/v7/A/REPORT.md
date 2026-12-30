# Track A | 30 retrospective comparisons | 2026-12-29 UTC

## Selection

The supplied selector ranked all 30 eligible predictions on the complete
1,315-row dev partition by unrounded MAE, then RMSE and then index. It
selected **30**, without a tie. Its submission and predictions were copied
from the frozen version without refitting, calibration or ensembling.
The separate control reproduced exactly before any fit exploration.

| Model | MAE | RMSE | Pearson | Spearman | R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control 00 | 1.38816549 | 1.64293780 | 0.73620042 | 0.74423915 | −1.33892957 |
| 26 | 0.18001857 | 0.26176554 | 0.96993302 | 0.97839523 | 0.94062551 |
| 29 | 0.17957656 | 0.26132369 | 0.97003467 | 0.97856867 | 0.94082579 |
| 30 | 0.17946732 | 0.26115844 | 0.97007280 | 0.97857746 | 0.94090061 |

Error units are kcal/mol. The selected result reduces dev MAE by about
87.1% relative to the untrained prior. The final difference from 29 was
only 0.00010924 kcal/mol. It decides selection under the contract, and is
too small to establish reliable superiority on other observations.

## Statistical construction

The sole input to each inference is the recorded base string and supplied
pairing graph. Canonical nesting in fit allows a direct indexing of opening
positions from one end against closing positions from the other. The
representation records local class counts and supported interactions.
An observed feature receives a numerical code derived directly from its
positions and chemical classes. The bits are simple numeric encodings.
No per-record identifier, learned embedding, external coefficients, reference
predictions or other records enter the function. Full structures act only
as recurring geometry categories. There are no full-record lookup tables.

Each training script joins the two fit files solely on their existing key,
then drops the key. A deterministic sparse matrix X is constructed from
24,979 fit examples. Columns present in fewer than five fit records are
omitted. This threshold requires some replication and limits very sparse
terms. The exact included names are the keys of coefficients.json. For each
target column y, estimate coefficients directly from

    (XᵀX + D) b = Xᵀy.

D has degree-independent default diagonal 6 and a nearly unpenalized
constant (10⁻⁷) to avoid singularity. The default expresses a small
pseudo-count of evidence for zero, on the same scale as the support floor.
The penalty diagnostic later checked that initial choice using fit only.
23 uses different constants by outcome. 24 uses a dictionary of constants
by group. No continuous optimization or gradient routine is involved.
Every source and fitted vector needed for each scored version is present.
Numerical solves are dense positive-definite for smaller bases and sparse
direct factorization for larger ones. Inference sums only the frozen active
coefficient vectors for the given input.

The winner has 12,674 active columns. Its three targets are measured
enthalpy H, corrected melting temperature T in °C and √(−H), with H negative
throughout fit. Let h, t and r denote the corresponding estimates. Define
h* = −r² for exactly one interruption on one side only and h* = h otherwise.
Return h* × [1 − 310.15/(273.15 + t)] in the supplied units. The numerical
temperatures and conversion come directly from the release. The choice of
which response to use follows a fit-only holdout check. No offset, rounding,
clipping of predictions, or dev-based estimation is used.

## What changed the decisions

1. **Control and simple counts.** The prior had a signed mean error of
   −1.314 kcal/mol on fit. Matched contrasts supported local orientation,
   loop edge and gap effects. The originally imposed end-placement effect
   had the wrong sign. Counts, local steps, unpaired contacts, cap identity,
   gap position and flanking identities in 01–06 reduced MAE to 0.32860.
2. **Response or geometry.** Cross-fitted fit residuals changed sign between
   gap classes. Conditional step strength, position-specific interruptions
   and closing contacts improved 08–10. The asinh response in 07 and 11
   lost twice. The two measured auxiliaries in 12 improved on 10 by 0.01768.
   They gave a different explanation of response curvature.
3. **Context reach.** Fit-only residuals still varied with terminal segments,
   repeated flanks and strength balance. The additions in 13–17 brought
   MAE to 0.20575. The entropy reparameterization in 18 lost slightly.
   A new fit diagnostic implicated a residue next to a three-pair segment.
   Testing that interaction in 19 and extending both faces in 20 lowered MAE
   to 0.18243. A generic local sequence-window expansion in 22 failed.
4. **Competing predictions.** The two shrinkage changes in 23–24 failed to
   beat 20. A separate conceptual route in 25 directly estimated cumulative
   outcome probabilities, constrained them to be monotone by pooling,
   and took their median crossing. It lost by 0.04315. This result tests
   that particular probability estimator, without discrediting conditional
   medians in general. Combining short and longer faces in 26 improved on
   20. Restricting both in 27 lost some of the advantage.
5. **What survived simplification.** The extra long windows in 28 worsened
   MAE very slightly. The fit-motivated switch in 29 and shared short faces
   across opposed contacts in 30 each helped slightly. Retain 30 under
   the required rule. These last effects are too small for a strong
   interpretation. See the signed changes and the full ordered record in
   results.csv, each preregistration and decision, and audit/discussion files.

## Scope, risks and transfer

The run used fit outcomes only for training and internal diagnostics. Dev
was used by the official evaluation and selection procedures, with aggregate
results guiding later comparisons. The selected dev performance is adaptive.
It is neither an independent test estimate nor evidence that an interaction
causes a thermodynamic effect. Repeated contexts, uncommon geometries and
measurement noise may limit transfer. The mapping from a branching or open
graph to sparse features is a fallback. It was not validated as a general
description of unseen molecular structures. No experimental design or new
biological input was part of the exercise. No blind data or score was seen.

**Rule for another problem.** If an aggregate error curve suggests changing
a target scale, first check whether comparable subgroups have opposite
residual signs at that scale. Compare a shared transformation with a
group interaction on held-out training observations. This can expose a
missed conditioning variable. Sparse groups or leakage across repeated
contexts can make the diagnostic misleading.
