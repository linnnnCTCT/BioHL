from learn import Spec

plan = "Post-plateau challenge 2. Does the geometry of within-sequence matches or inverted matches help?"
specs = [
    Spec(
        "Direct word recurrence by distance",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 repeat_geometry:1800",
        100,
        "qrobust",
    ),
    Spec(
        "Inverted word recurrence by distance",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "qrobust",
    ),
    Spec(
        "Helical-lag excess over flanking lags",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 lag_contrast:1600",
        100,
        "qrobust",
    ),
]
