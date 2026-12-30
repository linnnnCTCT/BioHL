from learn import Spec

plan = "Can locally varying coefficients capture more GC dependence than one saturating gate?"
specs = [
    Spec(
        "Kernel-weighted fits on spatial features",
        "g word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950",
        160,
        "experts",
    ),
    Spec(
        "Local-linear correction of all slopes",
        "g word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950",
        200,
        "vary",
    ),
    Spec(
        "Tensor spline over GC and terminal ramp",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200",
    ),
]
