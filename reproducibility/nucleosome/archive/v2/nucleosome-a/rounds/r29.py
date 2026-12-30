from learn import Spec

plan = (
    "Can residual trees benefit from leverage correction or honest residual estimation?"
)
specs = [
    Spec(
        "Approximate leave-one-out residual trees",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "leverage",
    ),
    Spec(
        "Cross-fitted residual trees",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "honest",
    ),
    Spec(
        "Two-view correction on disjoint descriptor subsets",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "twoview",
    ),
]
