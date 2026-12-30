from learn import Spec

plan = (
    "Do directional terms saturate, couple to each other or vary with bulk composition?"
)
specs = [
    Spec(
        "Odd coordinate soft clipping and rectification",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 sat_ramp:1250",
    ),
    Spec(
        "Smooth coupled vector of end gradients",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 coupled:1800",
    ),
    Spec(
        "GC-dependent terminal contrast",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 end_gc:1650",
    ),
]
