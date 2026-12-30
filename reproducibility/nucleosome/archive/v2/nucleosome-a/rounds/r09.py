from learn import Spec

plan = "Are longer words informative after composition and lower-order words are controlled?"
specs = [
    Spec(
        "Joint model with shrunk fourth order",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 word4:7800",
    ),
    Spec(
        "Markov residuals of 4-mers",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 markov4:9000",
    ),
    Spec(
        "Motif diversity and concentration",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700",
    ),
]
