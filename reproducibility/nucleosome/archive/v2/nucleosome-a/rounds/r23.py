from learn import Spec

plan = "Does within-fragment context change the effect of base or dimer direction?"
specs = [
    Spec(
        "Local GC-weighted direction integral",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 local_signed:1100",
        100,
        "qrobust",
    ),
    Spec(
        "GC-specific oriented dimer response",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 pair_gate:2500",
        100,
        "qrobust",
    ),
    Spec(
        "Asymmetric ramp in repetitive versus diverse neighborhoods",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 run_ramp:1100",
        100,
        "qrobust",
    ),
]
