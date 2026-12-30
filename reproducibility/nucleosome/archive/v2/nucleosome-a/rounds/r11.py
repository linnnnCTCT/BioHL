from learn import Spec

plan = "Are symmetric compositional nonlinearities or within-GC skew penalties more useful than raw entropy?"
specs = [
    Spec(
        "Per-base hinge response by complementary pair",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 base_hinges:280",
    ),
    Spec(
        "GC-conditional skew invariants",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 skew_polynomial:800",
    ),
    Spec(
        "Soft density bumps on the composition simplex",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400",
    ),
]
