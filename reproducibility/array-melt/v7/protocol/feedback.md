# Feedback release

Use this directory only after reference 00 has been sealed and the coordinator has opened Stage 1. Place the entire `feedback` directory beside `task.md`. Keep it outside every submission. The assigned track restrictions remain in force. Both tracks receive the same files.

Each labels file contains a key, the signed target `dg37` in kcal/mol, and two auxiliary training quantities, folding enthalpy `dh` in kcal/mol and corrected melting temperature `tm` in °C. The target is defined by `dh * (1 - 310.15 / (273.15 + tm))`. These are already on the scoring scale. The auxiliary columns are supplied solely for authorized training or feedback. The prediction program still receives only the two input strings.

- A may fit on fit labels including auxiliary quantities. Use dev to assess and choose versions, never for parameter fitting or calibration.
- B may run the integrity check and evaluator and use aggregate dev metrics for hypothesis revision. Do not read or analyze the label files directly. Do not fit using either partition. Preserve the sealed hypotheses and derivations for audit.

Run from the prior directory. The output pathname must be new. Repeat for each eligible index, keeping a separate submission and seal under each directory.

```sh
python -B feedback/check_feedback.py
python -B runner.py candidates/01/submission dev.csv candidates/01/dev.csv
python -B feedback/evaluate.py dev candidates/01/dev.csv
python -B seal.py candidates/01/submission > candidates/01/seal.sha256
python -B feedback/select_final.py candidates > ranking.json
```

Run the last command only after all 30 eligible versions have full predictions. The frozen label-free reference 00 is a separate control and is scored on dev outside this ranking. Record all scored attempts. Do not replace low-scoring candidates or count repeated runs as distinct versions. Preserve code, assets, environment, commands and prediction files for independent reproduction. Keep a track-specific compliance note for each version. The coordinator audits eligibility and verifies the seals before any blind evaluation.
