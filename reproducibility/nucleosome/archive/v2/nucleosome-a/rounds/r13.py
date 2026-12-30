from learn import Spec

plan = "Can strand-odd motif imbalances supply useful even invariants without breaking RC symmetry?"
specs = [
    Spec(
        "Signed dimer imbalance products",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 dimer_orbits:1700",
    ),
    Spec(
        "Complement-asymmetric trimer abundance",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 trimer_orbits:3800",
    ),
    Spec(
        "Directional composition toward ends",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 entropy:700 simplex:1400 odd_modes:900",
    ),
]
