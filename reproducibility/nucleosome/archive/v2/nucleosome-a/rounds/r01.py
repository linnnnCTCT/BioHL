from learn import Spec

plan = "Can smooth composition response, local tails or a length-specific run penalty improve the original patch?"
specs = [
    Spec("Piecewise GC susceptibility", "word2 word3 patch5 gc_spline"),
    Spec("Local GC tails and dispersion", "word2 word3 shape gc_tails:350"),
    Spec("Histogram of A/T tract lengths", "word2 word3 patch5 run_hist:450"),
]
