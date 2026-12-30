from learn import Spec

plan = "Can a kernel on interpretable joint coordinates recover interactions missed by hand-specified terms?"
specs = [
    Spec(
        "Gaussian sections on GC and gradients",
        "g ramp word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "sections",
    ),
    Spec(
        "Empirical low-rank kernel with composition skew",
        "g ramp skew_polynomial:800 word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "nystrom",
    ),
    Spec(
        "Symmetric polynomial on gradients and tract burden",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "second",
    ),
]
