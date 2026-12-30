# 29 · lower error relative to 28

Recorded 2026-12-29T14:16:33.491037+00:00. On all 1315 dev rows, MAE was 0.688963736, a change of -0.011343224 kcal/mol. RMSE changed by -0.013181793 kcal/mol. See metrics.json for full precision and all secondary metrics.

Retain the joint topology calculation pending the final simpler check. It improves absolute errors over both component models, but loses some ordering agreement versus 28. The fit witness classes are disjoint, so complementary improvements would not by themselves demonstrate a physical interaction.
