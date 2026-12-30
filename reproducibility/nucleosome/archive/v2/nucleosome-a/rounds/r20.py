from learn import Spec

plan = "Would direct pairwise order fitting or variance-robust scoring preserve the quadratic gain?"
specs = [
    Spec(
        "Sampled pairwise comparison regression",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "pairwise",
    ),
    Spec(
        "Midrank quadratic estimator",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "qrank",
    ),
    Spec(
        "Huber quadratic estimator",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "qrobust",
    ),
]
