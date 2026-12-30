from learn import Spec

plan = "Do latent rotational register, fixed dyad phase or two half-fragment alignment matter predictively?"
specs = [
    Spec(
        "Register-marginalized helical contrast",
        "word2 word3 patch5 gc_spline helical:650",
    ),
    Spec("Symmetric dyad-locked projections", "word2 word3 patch5 gc_spline dyad:850"),
    Spec(
        "Agreement of separately phased halves",
        "word2 word3 patch5 gc_spline halves:800",
    ),
]
