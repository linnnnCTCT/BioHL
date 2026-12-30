from learn import Spec

plan = "Do inverted matches carry information beyond chance pairing or long exact substrings?"
specs = [
    Spec(
        "Expected-count correction for opposite strands",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_centered:1800",
        100,
        "qrobust",
    ),
    Spec(
        "Concentration of opposing alignments around a center",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 reflection:1400",
        100,
        "qrobust",
    ),
    Spec(
        "Nonlinear residuals with inverted geometry",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250 inverse_geometry:1800",
        100,
        "res_tree",
    ),
]
