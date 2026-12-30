# Development history and aggregate provenance

- V33: `v33_development_trajectory.tsv` is copied from [the pinned original Git record](v33_development_trajectory.tsv). 90 candidates, all three groups, only A29 on TEST.
- R1-REF: `r1_ref_development_export.csv` and `r1_ref_metrics_export.csv` are the read-only tabular exports of the original custodian's aggregate evaluation files (2026-12-30), excluding the Library rendering wrappers. They reproduce displayed values; the original CSV byte serialization was not verified here, so these are not represented as byte-identical source files. Original file digests from custodian receipt: DEV `d38b0fe418f1813beaefe94a055a346ce0ff1c1e60fad6f2c3ad597d1866ee76`, metrics `a1f011a44043b3e3b693b9ec93ab24733657caa56fdc28e2fdad0a92381763db`.

The R1 DEV table contains 60 candidates (30 per arm) with original iteration numbers, AP, batch winners, frozen winner flags, CPU seconds and available failure-analysis aggregates. It is not a log of all intermediate code. No test samples or labels were reconstructed from metrics or summaries.

The [redacted historical author task instructions](../author_prompts.zh.md) include 11 actual messages per V33 group and two per R1 group (initial and frozen-DEV diagnostic instructions), copied from conversation history. The source is the author messages, not a synthetic or retrospective prompt.
