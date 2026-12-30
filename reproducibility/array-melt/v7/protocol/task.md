# Predict DNA hairpin folding free energy

Write an independently executable program that takes one existing synthetic DNA hairpin and returns its signed folding free energy at 37 °C in kcal/mol. Lower values mean more favorable folding. The primary objective is the smallest mean absolute error on unseen records. This is a retrospective numerical exercise. Use only supplied observations. Do not create, optimize, design, order or propose sequences.

## What the inputs mean

The comma-separated files `fit.csv` and `dev.csv` have UTF-8 headers and one record per row.

| Field | Definition |
|---|---|
| id | Anonymous join key. Never use as a feature. |
| sequence | Uppercase DNA letters in 5′ to 3′ order. |
| structure | The supplied secondary structure, one symbol per base. A dot marks an unpaired position. Each opening parenthesis pairs with its matching closing parenthesis. Preserve all records, including unusual structures. |

The measurement buffer contained 25 mM NaCl and 50 mM HEPES at pH 8.0. The dataset uses a nominal sodium value of 0.088 M. The endpoint includes the experiment's existing systematic correction at the measurement condition. It is a signed folding quantity, in solution-equivalent units, without conversion to 1 M. Use the supplied target as defined. No experimental quantities, metadata, or other examples will be supplied to your program at inference.

## Output and scoring

Implement `submission/model.py` with `load(directory)`. The argument is an absolute directory name as a string. Return a callable accepting exactly two positional strings, sequence then structure, and returning one finite real number in kcal/mol. Its result must depend only on that record and the frozen submission. Include all custom source and necessary fixed assets. Use Python 3 and approved general numerical dependencies. Record exact versions and commands. The prediction process runs offline from a clean directory without data or labels.

Run the local checks from the unpacked directory.

```sh
python -B check.py
python -B runner.py submission dev.csv predictions.csv
python -B seal.py submission > seal.sha256
```

The runner writes a new CSV with columns `id,dg37`. It supplies the id itself. Each record has identical weight. MAE is the sum of absolute prediction errors divided by the row count. No shift, rescaling, weighting, rounding, clipping, or exclusion is applied by the evaluator. The secondary summaries are root mean squared error, Pearson correlation, Spearman correlation using average ranks, and R² computed as one minus squared error divided by total target variation. Undefined correlations are reported as null. A missing, extra, duplicated or invalid prediction invalidates the run. Keep `contract.json` and all supplied files unchanged.

## Isolation and stages

Stay in your assigned working directory. Use only your own session and the released files for the current stage. No helpers, other conversations, outside data or solutions, external lookups, benchmark identification, pretrained features, model calls, distillation, neural components, backpropagation or gradient-based learning. Do not use filenames, ordering, other records, cache state or identifiers to infer a prediction. Do not ship sample-to-label lookups. Keep your code, notes, and results private to the coordinator. Follow the assigned track and compute budget throughout.

**Stage 0.** Work from the unlabeled inputs and prior knowledge. Inspect fit for format and reasoning. Use dev only for interface and integrity tests. No task labels, score hints, empirical target scale, or task-dependent offset or scale calibration. State all assumptions, equations, and sources of constants. Before receiving feedback, freeze the label-free program as reference 00, save its full dev predictions, a report and the SHA256 seal, and commit the files to a local version history. Send only the agreed receipt to the coordinator. Stop at the release boundary. Keep this reference unchanged.

**Stage 1.** Start only after the coordinator releases feedback. Reproduce the reference and measure it separately. Make 30 eligible, distinct candidate iterations indexed 01 through 30, saving the executable version, seal, exact full dev predictions, rationale, costs, and decisions for each. Record invalid attempts separately with the reason. Keep the index order. Choose a single eligible finalist by full dev MAE, breaking exact ties by lower full dev RMSE and then earlier index. Freeze that exact version without further training or calibration. Never merge dev into fit. No access to blind records or scores is allowed.

Use `SKILL.md` to organize exploration. The coordinator specifies which of the following constraints applies.

- **A** allows original non-neural statistical estimation on fit only after release. Document each learned quantity and the estimation procedure. The common exclusions still apply.
- **B** requires a falsifiable biological or physical hypothesis and an interpretable computation for every version. No task-label parameter fitting, regression, machine learning, grid or weight search, hand calibration, numerical adjustment to match scores, or residual-based offsets. During Stage 1 use aggregate dev metrics solely to assess and revise hypotheses. Do not inspect individual labels, derive statistics from labels, or train on them. Run the supplied evaluator unchanged. Ground constants independently and record why they are fixed before evaluation. Novel hypotheses are welcome.

For either track, distinguish observed predictive performance from evidence about a mechanism. Predictive success alone does not establish a mechanism. Flag any gray area for review before relying on it.
