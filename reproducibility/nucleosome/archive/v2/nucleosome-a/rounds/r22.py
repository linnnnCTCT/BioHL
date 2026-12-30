from learn import Spec

plan = "Can a second stage on training residuals detect thresholds or local regimes?"
specs = [
    Spec(
        "Shallow randomized residual trees",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "res_tree",
    ),
    Spec(
        "Binned empirical shrinkage backfit",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "res_bin",
    ),
    Spec(
        "Landmark kernel residual smoothing",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "res_smooth",
    ),
]
