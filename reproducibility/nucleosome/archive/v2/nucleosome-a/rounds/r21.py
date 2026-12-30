from learn import Spec

plan = "Does structured periodicity become visible conditional on composition and end gradients?"
specs = [
    Spec(
        "Three-base register imbalance and phase-free codon contrast",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 three_phase:1300",
        100,
        "qrobust",
    ),
    Spec(
        "Background-dependent helical register",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 phase_by_gc:1750",
        100,
        "qrobust",
    ),
    Spec(
        "Local bend proxies modulated by composition",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 energy_gate:1400",
        100,
        "qrobust",
    ),
]
