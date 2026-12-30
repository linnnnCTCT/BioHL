from learn import Spec

plan = "Which complementary pair carries the end-to-end difference, and does a local log-ratio help?"
specs = [
    Spec(
        "Terminal A versus T only",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 terminal_at:950",
    ),
    Spec(
        "Terminal C versus G only",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 terminal_cg:950",
    ),
    Spec(
        "Pseudocount log-odds at opposing ends",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 end_log:950",
    ),
]
