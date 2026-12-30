"""Run one round, resume it or reproduce an individual logged result."""

import os

for env in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[env] = "1"
import copy
import hashlib
import json
import pickle
import resource
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from datetime import datetime, timezone

from candidates import PLANS
from metrics import load, folds, metrics, summarize, digest, best

FOLDER = Path("records")
START = Path(".local/start")
FILES = (
    "protocol.md",
    "partitions.json",
    "core.py",
    "metrics.py",
    "requirements.txt",
    "prepare.py",
    "run.py",
)


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def elapsed():
    return round(time.time() - float(START.read_text()), 2)


def save(p, obj):
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(p)


def timed(fn, *a):
    t = time.perf_counter()
    u = time.process_time()
    value = fn(*a)
    return value, round(time.perf_counter() - t, 6), round(time.process_time() - u, 6)


def evaluate(key):
    x, y, c, g = load("train")
    xd, yd, cd, _ = load("dev")
    assert set(c).isdisjoint(cd)
    parts = [
        (x[~v], y[~v], x[v], y[v], sorted(map(int, set(c[v])))) for v in folds(c, g)
    ]
    parts.append((x, y, xd, yd, sorted(map(int, set(cd)))))
    out = []
    idea, model = PLANS[key]
    for t, target, v, answer, chs in parts:
        obj = copy.deepcopy(model)
        _, fw, fc = timed(obj.fit, t, target)
        p, pw, pc = timed(obj.predict, v)
        out.append(
            dict(
                n=len(p),
                chromosomes=chs,
                fit_wall_s=fw,
                fit_cpu_s=fc,
                predict_wall_s=pw,
                predict_cpu_s=pc,
                **metrics(answer, p),
                complexity=obj.complexity,
                model_bytes=len(pickle.dumps(obj, protocol=5)),
            )
        )
    return dict(
        id=key,
        hypothesis=idea,
        **summarize(out),
        evaluations=out,
        rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )


def echo(r):
    a = r["evaluations"][-1]
    print(
        r["id"],
        " ".join(
            f"{x:.6f}" for x in [r["score"], r["cv"], r["dev"], a["pearson"], a["rmse"]]
        ),
        "folds",
        *[round(b["spearman"], 5) for b in r["evaluations"][:3]],
        "fit",
        round(a["fit_wall_s"], 2),
        "s",
        flush=True,
    )


def submit(k):
    p = FOLDER / (k + ".json")
    if p.exists():
        echo(json.loads(p.read_text()))
        return
    src = Path("candidates.py").read_bytes()
    code = hashlib.sha256(src).hexdigest()
    began = now()
    proc = subprocess.run(
        [sys.executable, __file__, "worker", k], text=True, capture_output=True
    )
    if proc.returncode:
        print(proc.stderr[-2000:], flush=True)
        with (FOLDER / "errors.jsonl").open("a") as f:
            f.write(
                json.dumps(
                    dict(
                        id=k,
                        code=code,
                        at=began,
                        status=proc.returncode,
                        exception=proc.stderr.splitlines()[-1][:180]
                        if proc.stderr
                        else "killed",
                    )
                )
                + "\n"
            )
        raise RuntimeError(k)
    result = json.loads(proc.stdout)
    result.update(
        began=began,
        finished=now(),
        elapsed_s=elapsed(),
        program_sha256=code,
        source_bytes=len(src),
    )
    save(p, result)
    echo(result)


def main():
    command, key = sys.argv[1:]
    if command == "worker":
        print(json.dumps(evaluate(key)))
        return
    if command == "replay":
        result = evaluate(key)
        echo(result)
        old = json.loads((FOLDER / (key + ".json")).read_text())
        for a, b in zip(result["evaluations"], old["evaluations"]):
            for m in ("spearman", "pearson", "rmse"):
                assert abs(a[m] - b[m]) < 1e-8, (m, a[m], b[m])
        print("Replay agrees")
        return
    if command != "round":
        raise ValueError("Use round, worker or replay")
    FOLDER.mkdir(exist_ok=True)
    if not START.exists():
        START.write_text(str(time.time()))
    fingerprint = {p: digest(p) for p in FILES}
    lock = Path("fingerprint.json")
    if not lock.exists():
        save(lock, fingerprint)
    if json.loads(lock.read_text()) != fingerprint:
        raise ValueError("Changed protocol or runtime")
    i = int(key)
    assert 0 <= i <= 30
    keys = ["ref"] if i == 0 else [f"{i:02}{s}" for s in "abc"]
    prior = ["ref"] + [f"{j:02}{s}" for j in range(1, i) for s in "abc"]
    source = Path("candidates.py").read_bytes()
    if i:
        for k in prior:
            r = json.loads((FOLDER / (k + ".json")).read_text())
            assert (
                hashlib.sha256(source[: r["source_bytes"]]).hexdigest()
                == r["program_sha256"]
            ), k
    assert all(k in PLANS for k in keys)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(submit, keys))
    if i:
        rows = [
            json.loads((FOLDER / (k + ".json")).read_text()) for k in prior[1:] + keys
        ]
        print(
            "round winner",
            best(rows[-3:])["id"],
            "incumbent",
            best(rows)["id"],
            "age",
            elapsed(),
        )


if __name__ == "__main__":
    main()
