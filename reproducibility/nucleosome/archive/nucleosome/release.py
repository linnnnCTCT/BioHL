"""One-shot, multi-model, paired test. Close the latch before opening outcomes."""

import json
import pickle
import time
import resource

import numpy as np

import data
from metrics import matrix, KEYS
from suite import ROOT, RUNS, assert_locked_inputs
from policy import predict


def blocks(chrom, group):
    result = []
    for c in sorted(set(chrom)):
        unique = np.unique(group[chrom == c])
        bucket = [np.flatnonzero(group == g) for g in unique]
        data.check(
            all((chrom[ix] == c).all() for ix in bucket), "block crosses chromosomes"
        )
        result.append(bucket)
    return result


def draw(rng, strata):
    return np.concatenate(
        [
            bucket[j]
            for bucket in strata
            for j in rng.integers(0, len(bucket), len(bucket))
        ]
    )


def report(y, p, chrom, group, lock):
    names = lock["contestants"]
    reference = names.index(lock["selections"]["hl"])
    rng = np.random.default_rng(lock["bootstrap_seed"])
    strata = blocks(chrom, group)
    full = matrix(y, p)
    boot = np.empty((lock["resamples"], len(names), len(KEYS)))
    for b in range(len(boot)):
        ix = draw(rng, strata)
        boot[b] = matrix(y[ix], p[ix])
    data.check(np.isfinite(boot).all(), "degenerate bootstrap")

    def interval(v):
        return np.quantile(v, [0.025, 0.975]).tolist()

    def values(a):
        return {n: dict(zip(KEYS, a[j].tolist())) for j, n in enumerate(names)}

    by_chrom = {}
    for c in np.unique(chrom):
        ix = chrom == c
        by_chrom[str(c)] = dict(
            n=int(ix.sum()),
            blocks=len(np.unique(group[ix])),
            points=values(matrix(y[ix], p[ix])),
        )
    return dict(
        n=len(y),
        n_unique_outcomes=len(np.unique(y)),
        blocks=sum(map(len, strata)),
        points=values(full),
        by_chromosome=by_chrom,
        ci95={
            n: {k: interval(boot[:, j, i]) for i, k in enumerate(KEYS)}
            for j, n in enumerate(names)
        },
        hl_minus={
            n: dict(
                delta=float(full[reference, 0] - full[j, 0]),
                ci95=interval(boot[:, reference, 0] - boot[:, j, 0]),
            )
            for j, n in enumerate(names)
            if j != reference
        },
    )


def latch(root):
    with (root / "release.started").open("x") as f:
        f.write("One joint test readout. No development after this point.\n")


def release():
    data.check(not (ROOT / "release.started").exists(), "release already started")
    lock = assert_locked_inputs()
    data.fetch()
    rows = data.load("test")
    seqs = [r[0] for r in rows]
    chrom, group = [np.array([r[i] for r in rows]) for i in (1, 2)]
    columns, timings = [], {}
    start = time.perf_counter()
    cpu = time.process_time()
    for name in lock["contestants"]:
        params = pickle.loads((RUNS / name / "fit.pkl").read_bytes())
        tic = time.perf_counter()
        col = predict(name, params, seqs)
        timings[name] = time.perf_counter() - tic
        data.check(len(col) == len(rows) and np.isfinite(col).all() and col.std() > 0)
        columns.append(col)
    p = np.column_stack(columns)
    np.save(ROOT / "joint_predictions.npy", p)
    predhash = data.sha(ROOT / "joint_predictions.npy")
    # Start the only test-label access after all scores have been produced.
    latch(ROOT)
    y, pairing = data.outcomes(rows)
    y = np.asarray(y)
    np.save(ROOT / "joint_target.npy", y)
    result = report(y, p, chrom, group, lock)
    result.update(
        predictions_sha256=predhash,
        labels_sha256=data.sha(ROOT / "joint_target.npy"),
        pairing=pairing,
        freeze_sha256=data.sha(ROOT / "freeze.json"),
        predict_sec=timings,
        total_sec=time.perf_counter() - start,
        cpu_sec=time.process_time() - cpu,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    data.dump(ROOT / "test_result.json", result)
    print(
        json.dumps({k: result[k] for k in ("points", "hl_minus", "pairing")}, indent=2)
    )


if __name__ == "__main__":
    release()
