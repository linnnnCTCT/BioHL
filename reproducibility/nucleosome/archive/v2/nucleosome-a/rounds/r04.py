from learn import Spec

plan = "Do ordinal objectives and robust regression reduce the influence of unusual measurements?"
specs = [
    Spec("Empirical mid-CDF objective", "word2 word3 patch5 gc_spline", 100, "cdf"),
    Spec("Gaussianized midranks", "word2 word3 patch5 gc_spline", 100, "gaussian"),
    Spec(
        "Huber reweighting by residual MAD",
        "word2 word3 patch5 gc_spline",
        100,
        "huber",
    ),
]
