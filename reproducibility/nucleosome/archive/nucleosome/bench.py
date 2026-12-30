"""Fit each specified policy independently and score only on development."""

import json
import pickle
import resource
import sys
import time

import numpy as np

import data
import policy
from metrics import metrics, contrast


def visible(part):
    data.check(part in ("train", "dev"), "no test in bench")
    rows = data.load(part)
    values = json.loads((data.ROOT / (part + ".json")).read_text())["y"]
    data.check(len(values) == len(rows))
    return [r[0] for r in rows], np.array(values)


def run(name, parent):
    dest = data.ROOT / "runs" / name
    dest.mkdir(parents=True, exist_ok=False)
    train, y = visible("train") if name != "zero" else ([], None)
    dev, target = visible("dev")
    start = time.perf_counter()
    cpu = time.process_time()
    params, meta = policy.fit(name, train, y)
    t1 = time.perf_counter()
    p = np.asarray(policy.predict(name, params, dev), dtype=np.float64)
    t2 = time.perf_counter()
    spent = time.process_time() - cpu
    data.check(p.shape == target.shape and np.isfinite(p).all() and p.std() > 0)
    state = dest / "fit.pkl"
    state.write_bytes(pickle.dumps(params, protocol=5))
    np.save(dest / "dev.npy", p)
    result = dict(
        name=name,
        model=meta,
        n_fit=len(train),
        n_dev=len(p),
        dev=metrics(target, p),
        fit_sec=t1 - start,
        dev_sec=t2 - t1,
        cpu_sec=spent,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        state_bytes=state.stat().st_size,
        state_sha256=data.sha(state),
        dev_sha256=data.sha(dest / "dev.npy"),
    )
    if parent:
        old = np.load(data.ROOT / "runs" / parent / "dev.npy")
        result.update(parent=parent, changes=contrast(target, old, p))
    data.dump(dest / "result.json", result)
    print(json.dumps(result))


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
