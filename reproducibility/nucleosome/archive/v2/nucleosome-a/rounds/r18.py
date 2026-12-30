from learn import Spec

plan = (
    "Does a GC-specific spatial template help, and can skew replace GC as a moderator?"
)
specs = [
    Spec(
        "Joint ramp and nonlinear gradient strength",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
    ),
    Spec(
        "Smooth tensor over signed positional harmonics",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 mode_tensor:2200",
    ),
    Spec(
        "Gradient gated by global strand asymmetry",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 ramp_skew:1100",
    ),
]
