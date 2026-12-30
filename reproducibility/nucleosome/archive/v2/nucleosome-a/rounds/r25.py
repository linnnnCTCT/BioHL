from learn import Spec

plan = "Can explicit noise modeling weight observations more effectively than Huber regression?"
specs = [
    Spec(
        "Student-t scale mixture reweighting",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "student",
    ),
    Spec(
        "Heteroscedastic feasible least squares",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "fgls",
    ),
    Spec(
        "Two-variance Gaussian contamination EM",
        "g ramp patch5 word2 word3 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_contrast:950 ramp_tensor:1200 sat_ramp:1250",
        100,
        "mixture",
    ),
]
