from learn import Spec

plan = "Last budgeted challenge. Can actuation by slope, order or sparse regions complement the global robust fit?"
specs = [
    Spec(
        "Equal-weight ordinal and raw-scale predictions",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "dual_target",
    ),
    Spec(
        "Local slopes blended with residual rules",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "dual_slope",
    ),
    Spec(
        "Tree correction gated by local training support",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "support",
    ),
]
