from learn import Spec

plan = "Does a symmetric positional profile add predictive information after global GC and words?"
specs = [
    Spec(
        "Symmetric low-frequency GC field", "word2 word3 patch5 gc_spline gc_modes:900"
    ),
    Spec(
        "Piecewise unwrapping from either end",
        "word2 word3 patch5 gc_spline gc_caps:300",
    ),
    Spec(
        "Words weighted towards the center",
        "word2 word3 patch5 gc_spline word_center:1850",
    ),
]
