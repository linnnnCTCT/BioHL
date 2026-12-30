from learn import Spec

plan = "Can the statistical price of motifs depend on the compositional background?"
specs = [
    Spec(
        "GC-varying dinucleotide coefficients",
        "word2 word3 patch5 gc_spline gc_pairs:1000",
    ),
    Spec(
        "Saturating GC gate on trinucleotides",
        "word2 word3 patch5 gc_spline gc_tri:2200",
    ),
    Spec(
        "A/T tract by background susceptibility",
        "word2 word3 patch5 gc_spline gc_runs:500",
    ),
]
