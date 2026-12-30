# Phase 2 · Independent yeast search A

Locked before outcome access. Reference protocol and sample definition only from
`linnnnCTCT/biology-heuristic-learning` at `29072141902464a2109daa930ab849e5d4ace10b`
(data.py, policy.py, observations.py, zero.py). Use the iterative program
search idea described [here](https://github.com/Trinkle23897/beating-neural-nets/blob/HEAD/beating-neural-nets.md).
No result imports, joint author deliberation, other branches, benchmark release
code, repository checkout or new labels. Own root history. Do not run a final evaluation.

## Boundary

GSE13622, GSM355007, GPL7641. Verify the original three compressed sources.
Rebuild the ES_ yeast non-control 150 nt sample and original 13622-seeded
chromosome draw, reverse complement collapse, cross-chromosome exclusions
(shared canonical 40-mer or Levenshtein distance <=15 in either orientation,
transitive), ORF/10 kb/overlap block IDs and canonical lexical order.
The isolated preprocessing job can access the mixed public files. Use only
identifier, metadata and sequence fields required to reconstruct membership
before applying an allowlist. Decode numeric LogRatio_Counts and cross-check
SOFT COUNT only for retained training and development IDs, mean across exact
strand duplicates. Release just train and dev to local space. No reading
sealed outcomes, scoring, prediction or feature feedback on the remaining
partition. It was evaluated in phase one and is not a fresh blind test.
Fail closed on unexpected hashes. No metadata features and no transductive
scaling. Each prediction depends only on one sequence and the training fit.

## Metrics and choice

Group training chromosomes into three folds by placing the largest (ties by
ascending numeric id) first into the fold with fewest rows (ties by index).
Hold each fold out once. Fit everything, including empirical scaling, thresholds,
calibration, residuals and blend estimation, within the corresponding training
slice. Transformations defined solely per sequence can be reused across folds.
Also refit on all training rows and predict the original fixed development set.
Report Spearman rho with midranks, Pearson r, RMSE on raw log ratios, separately
for each fold, the arithmetic mean of folds and pooled development. No clipping
unless part of a named model. Primary score S = (development rho + mean fold
rho)/2. Select largest S, exact ties by fewer fitted scalars then candidate
ID. Material gain means at least 0.001 in S over the last material best.
A smaller improvement can still win. No ranking by inspection. Each round
records three new executable policies before feedback and a decision based on
that feedback. No row-level or residual inspection. Consider both reused
development data and inner CV adaptive. Neither estimates unbiased future error.

## Budget and cost

CPU only. Seed 13622 for split and randomized fits. One numerical thread per
candidate, up to three candidates at once. No neural nets, pretrained
representations, teacher targets or inference-time prompts. Fix four ineligible
references before search. R0 uses the first-stage prior with training affine
calibration. R1 uses the first-stage patch ridge. R2 uses standardized
RC-pooled word counts of lengths 2 through 5 with ridge penalty 1800. R3 uses
128 extremely randomized trees on the patch features, minimum leaf size 8,
max_features=0.8. Separate references and diagnostic ablations never count.
Log scalar and design dimensions, serialized bytes (in memory), process peak
RSS, feature work, training fit and development inference wall and process CPU
time, CV time, round time and elapsed agent time from the first workspace
inspection (UTC). No fitted artifacts in Git. Rejected runs stay in the ledger.

Minimum 20 adaptive rounds and 60 valid candidates over at least five
structures, hard limit 30 rounds or 90 valid candidates. Any six consecutive
rounds without material improvement require two qualitative departures, tried
proactively before the cap as needed. Stop after the minimum only if a plateau
of at least six rounds includes two such distinct departures with recorded
failure to improve, or if the cap is met. Otherwise continue. A product limit
requires a resumable checkpoint, never an early declaration of success.
Freeze exactly one eligible candidate by S, preserve failures and report
matched ablations of sequence priors and statistical terms. Do not infer
biological mechanisms or absence of positional effects from predictive deltas.
