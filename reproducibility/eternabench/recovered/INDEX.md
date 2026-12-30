# EternaBench V15 Q17 — recovered original aggregate evidence

> **Later recovery:** the original custodian subsequently recovered the original E0 and C10 source, original data gate/scorer and all accepted author versions. See the [current task README](../README.md). Statements below about missing files describe this earlier aggregate ZIP only.

The actual original aggregate pack `Q17-final-aggregates-private.zip` (SHA-256 `d544e8292f4519733bf3f00fd82a6c59ffbf36ab457658a83377ea66f0886a91`) contained six aggregate-only files and no sequences, true labels or individual predictions. CRC and all five member digests in the original receipt passed; independently saved standalone terminal result and final report exactly matched their corresponding ZIP members. Original receipt noted its historical intended audience was the private scheduler; this copy is being staged into the research owner's private project at their request. Confirm publication scope before changing repository visibility. No signature-verification key or private cryptographic material was recovered or copied.

| Evidence class | Status |
|---|---|
| Final E0/E1 predictor + parameters | missing; not present in aggregate/source archives. No reconstruction of the rule claimed. |
| Data construction + precise membership | original_recovered_unverified for upstream source and aggregate counts: original report documents pinned EternaBench commit, 514/258/377 constructs, groups and sample-selection criteria. Exact row split/label mapping not available in recovered archive. |
| Sample predictions + scorer | Individual predictions and original scorer missing. Complete original terminal aggregate JSON, scores TSV, paired advantages TSV, DEV trajectory and receipt are available. New `verify_aggregate.py` is explicitly a reconstructed aggregate-only consistency checker; no original predictive program or sample test rerun. |
| Original prompt/skill and history | original_verified for original study author `author/E-instructions.md` (E0 zero-label and iterative E constraint, including historical 240-line cap) and `audit/dev_history.tsv` (E0–C11 with fixed selection of C10). Full intermediate code, standalone skill and direct D task program missing. No private counterexample payloads or encrypted submissions released. |

```sh
python3 verify_aggregate.py
```
The new checker passed against the exact historical archive using in-memory ZIP reads: all five receipt members, aggregate metrics/paired tables and historical selection C10. It does not verify the receipt signature or recreate raw forecasts. See the original report for weighting, noise-filtering and one-time test scope. Preserve the negative result rather than substitute a later experiment.
