# Decisions after feedback

See each program for its preceding hypothesis and exact formulas. Round 00 is ineligible.

### Round 00

Reference 00b achieved S 0.40331 and narrowly exceeded 00d, whose CV was slightly better. The much larger 00c regressed. Start with the local patch features, decomposing its five summary terms.

### Round 01

01a improved both rho summaries. Local tail loss improved CV only, while 01c improved dev with flat CV. Keep the hinges and condition on where the composition lies.

### Round 02

02a led by 0.00092, below the material threshold, with slightly worse CV. Central word weighting lost on both summaries. For 02c a name dispatch error blocked feature construction, logged and repaired before its first fit. The two completed programs were retained. Isolate rotation from slow positional effects by using 01a as anchor.

### Round 03

03b gave the best phase variant, with slightly higher development rho than 01a and lower CV. No tested rotation model showed a robust gain. This does not rule out position effects. Return to 01a to change the loss.

### Round 04

04c led the loss experiments on CV and trailed on dev. Rank transformations also traded a small CV gain for a dev drop. Prefer the untransformed scale for the next comparison.

### Round 05

05b improved dev and CV, with 05c strongest in CV. A GC-dependent sequence response warrants testing more flexible alternatives including separate local fits.

### Round 06

06b leads, but the 99-scalar 06c has better dev rho and error within a small score gap. Use 06c as an economical scaffold to isolate added local descriptors, retaining 06b in the selection pool.

### Round 07

07c trailed 06c by 0.00044 and the other location summaries lost more. Independent window summaries cannot represent cooperative effects. Retain 06c and change how windows are combined.

### Round 08

08a made a 0.00009 change over its scaffold, too little to call a material gain. The coupled model is only a proxy, not evidence of an energy scale. Try local order beyond trimers while protecting lower-order coefficients.

### Round 09

09c raised S by 0.01559 over the leader and improved every training fold. Explicit four-mers and conditional residuals were weaker. Decompose low-order strand imbalance from more general distributional summaries.

### Round 10

10a accounts for much of the gain but combining multiple orders still wins. Higher orders alone also helped. Test nonlinear curvature on the full composition simplex while respecting strand symmetry.

### Round 11

11c led by 0.00123 over 09c, with 11a ahead in mean CV. A smooth composition effect appears useful for prediction. Test spatial heterogeneity relative to the common 09c scaffold before combining terms.

### Round 12

12a improved CV by 0.00156 over 09c and lost on development. 12b went in the opposite direction. Retain the 11c leading composition surface. The original pooled spectrum loses information on complement asymmetry.

### Round 13

13c raised S by 0.01338 and all three fold correlations improved. A strand-odd base contrast times an odd positional function is RC even. The two abundance-only alternatives did not agree across dev and CV. Isolate orientation scales.

### Round 14

14b edges out 13c by 0.00095. A two-variable ramp recovered much of the gain. Separate A/T and C/G directions under the exact 14b encoding and test whether relative frequencies work better.

### Round 15

Both single-channel ablations 15a and 15b lose versus 14b while exceeding 11c. The log ratio is slightly weaker than the raw count contrast. Keep the two channels and test conditional rather than universal gradients.

### Round 16

16c improved both summaries and S by 0.00472 over 14b. Earlier 06b showed promise for local fits. Revisit localized estimators on a position-aware feature set, including a joint smooth alternative.

### Round 17

17b led by only 0.00012 over 17c while carrying 3586 fitted numbers instead of 195. Prefer 17c as a scaffold for subsequent modifications. The flexible GC response improved both metrics, so check gradients over a wider range of positions and shapes.

### Round 18

18a takes the lead. The gain of 0.000987 over 17b misses the 0.001 threshold and occurs mostly on dev. Higher spatial frequency does not consistently help. Test nonlinear feature maps estimated only inside each fit.

### Round 19

19c leads on S. 19b improved dev rho but reduced CV by more than 0.004 versus 19c and needs larger state. Revisit rank-specific objectives with the quadratic design and include explicit pairwise loss.

### Round 20

20c improved S by 0.00041 over 19c, mostly in CV, and sampled pairs lagged. Keep robust fitting and revisit the weaker phase hypotheses conditional on direction. The search minimum has been reached, but the plateau criterion has not.

### Round 21

21a through 21c all underperformed 20c. Do not use those particular phase descriptors in the leader. Check residual structure with piecewise rules and smoothing instead of appending more basis terms.

### Round 22

22a adds 0.00054 over 20c, at a cost of substantially more state. Bins and smoothing failed to improve. Before adopting trees, explore whether a specific positional interaction can carry the gain without the second stage.

### Round 23

23c effectively tied 20c and two richer contexts regressed. Try reducing effective dimension via spectral filters and learning group-specific shrinkage directly on training fits.

### Round 24

24c was strongest of the filters but had lower S than 19c. Severe truncation was harmful. Preserve the full quadratic representation and test estimators that allow heavy tails or composition-dependent noise.

### Round 25

Six rounds since the last material gain. Robust noise models were close but did not surpass 22a. Although the minimum and plateau conditions are met, take two additional structural challenges, first a conditional model tree and soft clustering with locally fitted regression corrections.

### Round 26

None of the model trees or soft gates exceeded 22a. The second structural challenge replaces single-window descriptors with pairwise recurrence over the entire fragment, including a specific helical-lag contrast.

### Round 27

27b improved S by 0.001024 over the last material anchor 19c, just crossing the prespecified threshold, and by 0.000073 over 22a. The plateau counter resets. The tiny edge needs explicit removal checks. Try complementary pairing statistics with corrections for base composition.

### Round 28

28c gave a further 0.000295 on S. Correcting matches for composition versus 27b had slightly better CV but worse dev. Check how training leverage, extreme inputs and bias of fitted residuals affect a second stage.

### Round 29

All three changes were under 0.00011 versus 28c. 29c leads by only 0.00004 over 29b, with nearly twice as many fitted numbers. One round remains. Test whether distinct prediction rules can be combined without fitting any blend to development outcomes.

### Round 30

Budget exhausted at 90 valid candidates and 30 adaptive rounds. The blended 30b wins by the locked score. Its improvement over 29c comes from development, with a small decrease of mean fold rho. This is an adaptive choice with real selection risk. No further candidate changes. Only pre-listed component-removal diagnostics and implementation checks follow.
