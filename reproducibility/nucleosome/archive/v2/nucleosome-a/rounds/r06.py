from learn import Spec

plan = (
    "Does a mixture of locally estimated response surfaces outperform a single GC gate?"
)
specs = [
    Spec(
        "Three overlapping GC experts", "g word2 word3 patch5 gc_spline", 200, "experts"
    ),
    Spec(
        "Continuous local linear GC regression",
        "g word2 word3 patch5 gc_spline",
        180,
        "vary",
    ),
    Spec(
        "Joint tract and motif susceptibility",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500",
    ),
]
