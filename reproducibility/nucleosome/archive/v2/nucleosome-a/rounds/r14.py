from learn import Spec

plan = "Is the directional gain driven by a broad ramp, penetration from the ends or directional motifs?"
specs = [
    Spec(
        "Linear A–T and C–G gradients",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 ramp:160",
    ),
    Spec(
        "Nested reciprocal terminal windows",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950",
    ),
    Spec(
        "Oriented dimer positional gradients",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 pair_modes:1750",
    ),
]
