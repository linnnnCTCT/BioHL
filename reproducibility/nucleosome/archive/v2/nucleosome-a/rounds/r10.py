from learn import Spec

plan = "Does the diversity gain come from base skew, higher-order diversity or rare-word occupancy?"
specs = [
    Spec(
        "Monomer diversity and strand imbalance",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 base_skew:700",
    ),
    Spec(
        "Higher-order concentration without monomers",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 high_entropy:700",
    ),
    Spec(
        "Support sizes and mass in singletons",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 rarity:700",
    ),
]
