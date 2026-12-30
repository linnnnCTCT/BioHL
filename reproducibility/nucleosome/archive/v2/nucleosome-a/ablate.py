"""Locked removals only. No policy registration and no new selection."""

from search import save, read, cohort, assign, combine, scores, stamp
import multiprocessing, concurrent.futures, time
import numpy as np
from features import DNA, cols
from learn import train, predict, affine, nonlinear, local_predict
from policy import SPEC, verify

DROP = {
    "no_direction": {"ramp", "end_contrast", "ramp_tensor", "sat_ramp"},
    "no_recurrence": {"inverse_geometry"},
    "no_spatial": {
        "ramp",
        "end_contrast",
        "ramp_tensor",
        "sat_ramp",
        "inverse_geometry",
    },
    "no_diversity_surface": {"entropy", "simplex"},
    "no_patch_or_run": {"patch5", "gc_runs"},
    "no_words": {"word2", "word3", "gc_tri"},
    "compact_only": None,
}
PRIORS = {
    "prior_no_gc": [1, 2],
    "prior_no_run": [0, 2],
    "prior_no_phase": [0, 1],
    "prior_only_gc": [0],
}


def prior_columns(seq):
    dna = DNA(seq)
    phase = np.abs(dna.wwss @ np.exp(2j * np.pi * np.arange(149) / 10.3))
    return cols(4 * (dna.g - 0.45), -1.2 * dna.tract[:, 4] / 150, 2 * phase / 149)


def setup():
    global folds, x, y, params, where, prior, n
    verify()
    a, c, target = cohort("train")
    b, _, dev = cohort("dev")
    n = len(a)
    folds = assign(c)
    y = np.r_[target, dev]
    u, params = SPEC.design(a)
    v, _ = SPEC.design(b)
    x = np.vstack((u, v))
    prior = np.vstack((prior_columns(a), prior_columns(b)))
    np.testing.assert_allclose(
        prior.sum(1), DNA(a + b).block("prior")[:, 0], atol=1e-13
    )
    one = DNA([a[0]])
    where = np.concatenate(
        [
            np.repeat(k, len(one.block(k)[0]))
            for k in (s.split(":")[0] for s in SPEC.blocks.split())
        ]
    )
    assert len(where) == x.shape[1]


def compare(task):
    start = time.perf_counter()
    output = {}
    if task in DROP:
        gone = DROP[task] if task != "compact_only" else set(where) - {"g", "patch5"}
        assert gone <= set(where)
        u = x.copy()
        u[:, np.isin(where, sorted(gone))] = 0.0
    else:
        u = x

    def append(key, truth, values):
        output.setdefault(key, []).append(scores(truth, values))

    for idx in (0, 1, 2, 3):
        tr = np.flatnonzero(folds != idx)
        va = np.flatnonzero(folds == idx) if idx < 3 else np.arange(n, len(y))
        if task in PRIORS:
            a = prior[:, PRIORS[task]].sum(1)
            append(task, y[va], np.polyval(np.polyfit(a[tr], y[tr], 1), a[va]))
            continue
        model, _ = train(SPEC, u[tr], y[tr], params)
        if task == "components":
            data = u[va]
            whole = predict(SPEC, model, data)
            (robust, _), local = model
            slopes = local_predict(local, data, "vary")
            core = affine(robust[1], cols(data, nonlinear(data, robust[0])))
            append("full", y[va], whole)
            append("local_only", y[va], slopes)
            append("no_residual_forests", y[va], 0.5 * (core + slopes))
            append("robust_only", y[va], core)
            append("no_local_slopes", y[va], 2 * whole - slopes)
        else:
            append(task, y[va], predict(SPEC, model, u[va]))
    summary = {k: combine(v[:3], v[3]) for k, v in output.items()}
    print(
        task,
        round(time.perf_counter() - start, 2),
        {k: round(v["S"], 7) for k, v in summary.items()},
        flush=True,
    )
    return summary


def run():
    setup()
    answer = {
        "prior": {k: read("logs/00a.json")[k] for k in ["dev", "cv", "folds", "S"]}
    }
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=3, mp_context=multiprocessing.get_context("fork")
    ) as pool:
        for outcome in pool.map(compare, ["components", *DROP, *PRIORS]):
            answer.update(outcome)
    for name, old in [
        ("full", "30b"),
        ("robust_only", "27b"),
        ("no_local_slopes", "29c"),
    ]:
        for split in ["dev", "cv"]:
            for k, v in answer[name][split].items():
                np.testing.assert_allclose(
                    v, read(f"logs/{old}.json")[split][k], atol=1e-10, rtol=0
                )
    save("ablation.json", answer)
    print("Matched stored components and full model", stamp())


if __name__ == "__main__":
    run()
