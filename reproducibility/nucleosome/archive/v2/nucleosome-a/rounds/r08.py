from learn import Spec

plan = "Do cooperative contact states or a partition over contiguous wraps improve a local summary?"
specs = [
    Spec(
        "Transfer recursion over neighboring contacts",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 contacts:350",
    ),
    Spec(
        "Marginalize over contiguous wrapped cores",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 wrap_states:350",
    ),
    Spec(
        "Register competition within contact patches",
        "word2 word3 patch5 gc_spline gc_tri:2200 gc_runs:500 rotation_cost:500",
    ),
]
