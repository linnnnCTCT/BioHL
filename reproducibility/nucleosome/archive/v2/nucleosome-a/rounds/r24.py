from learn import Spec

plan = "Can low-rank regression or empirical shrinkage protect against redundant interactions?"
specs = [
    Spec(
        "Orthogonal principal-subspace ridge",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "pcr",
    ),
    Spec(
        "Supervised Krylov latent-factor regression",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "pls",
    ),
    Spec(
        "Group empirical Bayes ridge",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "group_eb",
    ),
]
