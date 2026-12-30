from learn import Spec, PATCH

plan = "Fixed ineligible comparators. Establish prior calibration, original patch, long-word ridge and a nonlinear tree reference."
specs = [
    Spec("Affine sequence prior", "prior", 0),
    Spec("Original patch ridge", PATCH),
    Spec("Long spectrum ridge", "word2 word3 word4 word5", 1800),
    Spec("Extremely randomized trees", PATCH, fit="extra"),
]
