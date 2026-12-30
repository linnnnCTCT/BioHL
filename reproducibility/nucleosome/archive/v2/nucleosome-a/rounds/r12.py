from learn import Spec

plan = "Do runs of low local diversity matter beyond global motif entropy?"
specs = [
    Spec(
        "Worst-window monomer diversity",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 local_entropy:750",
    ),
    Spec(
        "Composition drift along the fragment",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 drift:800",
    ),
    Spec(
        "Divergence between ends and bulk",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 split_divergence:750",
    ),
]
