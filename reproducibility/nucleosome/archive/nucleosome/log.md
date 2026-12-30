# Decision record, in chronological order

See results/development.json for full metrics, parameters, parent contrasts, state and prediction checksums and measured resources. A large error means an absolute midrank difference of at least 0.25 of the dev population. A correction crosses below that threshold. Per-example replay stays local.

## R0 → R1

GC alone (0.3785) exceeds the prior (0.3733), which had Pearson 0.2616. The training-only rescaling fixes the offset but cannot improve its ordering. See ideas.md for the resulting plan. R1 uses question 1 (smoothed table) and 2 (capped features and a phase ablation). All scores below are development Spearman.

## R1 → R2

Table 0.3901, mechanics 0.3931, compact 0.3963. Phase removal fixed 55 large errors and created 45. The apparent gain in the high-penalty tail is largely within-group ordering (0.1594 for compact vs 0.0561 for GC) rather than removal of the average underestimate. The simple table is an actual alternate decision mechanism, but its within-tail rho was 0.0713. Failed early parallel logging for compact was replayed after mechanics finished, producing identical predictions.

An exploratory train residual screen after fitting GC indicated absolute pooled dinucleotide rank correlations up to ~0.09, versus at most 0.023 for GC in folded 5-base position bins. Signs of the larger dinucleotide terms agreed on dev. Prioritize hypothesis 3. Compare compact plus pair counts, add triples, then delete the original shape features on the same rows. If the pair model removes most of the residual, check longer-range dependencies before adding vocabulary.

## R2 → R3

Compact plus pairs reached 0.4189, triples 0.4284, deleting the compact block ("bag") 0.4292. A small win in overall order coincided with worse high-penalty rho (0.1790 to 0.1302). Of 1,849 dev cases, 51 high-penalty rows remained badly underestimated by every R2 model and compact. The screen in screen.py finds inconsistent lag and position effects, but similar residual directions for GC curvature, short tract burden and longer-window variation. These are exploratory screens, without multiplicity correction.

Run an explicit negative-control attempt at location (20-base end counts). Separately restore only GC curvature, tract burden and local GC dispersion to bag, then test fitting to midranks with a train-only conversion back to observed units. A smaller subset tests whether redundant extrema and manual position splits hurt. Reserve one HL slot for an ablation. No neighbor search yet: the smoothed table and weak evidence for discrete subpopulations make it lower priority.

## R3 → R4

Adding positions lowered dev rho to 0.4212. Restoring just five observations (GC curvature, capped tract burden, count of long tracts, GC dispersion over 24 and 60 bases) reached 0.4336, higher than bag across all three leave-one-chromosome-out subsets. The high-penalty subgroup returned to 0.1790. This gain is small. More rankings got worse than better and the 25-point cutoff saw 60 repairs and 65 regressions. Midrank-target fitting (0.4319) failed to improve it. Drop doublet counts in the last slot: adjacent triples already encode most doublet information, apart from boundary terms and regularization.

## R4 and control plan, before fitting any controls

Lean scored 0.4326. Select patch by development rho. The 0.001 margin is descriptive. It is an ordinary ridge predictor after feedback-guided feature selection. Neither causal feature discovery nor superiority to ridge follows. Implement an identical-design scikit-learn control to check this directly. Also report a separately selected ML subset that does not reuse the final hand features.

Ten fixed alternatives per control family. ML: 3/4/5-mer ridge, 2+3-mer ridge, two regularizations on the shared representation, two RBF SVRs, quadratic kernel SVR and boosted trees. NN: four small MLPs on the exact shared features, two on short-word counts, four tied-strand raw one-hot CNNs using one or two convolutional layers and fixed epochs. No pretraining. Same development selector, no epoch-based dev early stopping, single fitted model per candidate, one seed. The extra ML subset is descriptive. Independent family selection is the primary comparison. Budgets match by candidate count, not compute, exploratory screens or human/agent effort.

## Control outcomes (development only)

The plain-word control winner is ml3 at 0.4285. The shared-design ridge replicated patch within 3.89e-15 in its dev scores per sequence. RBF SVR with C=0.05 was the overall conventional winner (0.4369), followed by shared-design ridge and the tree model. The neural winner was the 32-unit shared-input MLP at 0.4388. Of the four raw sequence models the width-seven single convolution was best (0.4250). The deeper, longer CNN fell to 0.4014. No training via neural feedback occurred in the HL path, which was chosen before these results.

Freeze the three winners, prior, calibration, GC, plain-word winner, same-design ridge and each neural subfamily winner once (deduplicate names). Differences against the two overall control winners are primary. Final choice solely by development Spearman within family. Retain train-only fits from the recorded trials. Independent second execution checks the development workflow, never calls the test entry point.
