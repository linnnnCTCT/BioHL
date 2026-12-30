from learn import Spec

plan = "Do fragments with the same composition differ by the spatial distribution of weak segments?"
specs = [
    Spec(
        "End fraying and end asymmetry",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 fray:600",
    ),
    Spec(
        "Soft worst-site binding penalty",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 soft_spots:450",
    ),
    Spec(
        "Spatial distribution of tract burdens",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 run_position:850",
    ),
]
