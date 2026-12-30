from learn import Spec

plan = "Post-plateau challenge 1. Can learned regions with their own slopes help beyond constant residual leaves?"
specs = [
    Spec(
        "Model tree partitioned by observed response",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "mtree",
    ),
    Spec(
        "Model tree partitioned by residual dispersion",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "vtree",
    ),
    Spec(
        "Soft Voronoi gates on composition and gradients",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "regions",
    ),
]
