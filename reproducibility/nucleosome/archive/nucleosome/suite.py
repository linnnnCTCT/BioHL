"""Fixed replay of all candidates. No autonomous search over the test set."""

import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from controls import ML, NN
from data import ROOT, check, dump, sha

HL = {
    "table": "gc",
    "mechanics": "gc",
    "compact": "mechanics",
    "pairs": "compact",
    "triples": "pairs",
    "bag": "triples",
    "edge": "bag",
    "patch": "bag",
    "ranks": "patch",
    "lean": "patch",
}
PARENTS = {
    "zero": None,
    "cal": "zero",
    "gc": "cal",
    **HL,
    **dict.fromkeys([*ML, *NN], "patch"),
}
RUNS = ROOT / "runs"
CODE = [
    "zero.py",
    "data.py",
    "audit.py",
    "bench.py",
    "observations.py",
    "policy.py",
    "metrics.py",
    "controls.py",
    "suite.py",
    "release.py",
    "verify.py",
    "test_study.py",
    "run",
    "requirements.txt",
    "reproduce.sh",
]


def queue(names):
    for name in names:
        parent = PARENTS[name]
        cmd = ["./run", "bench.py", name] + ([parent] if parent else [])
        line = subprocess.check_output(cmd, text=True)
        print(name, round(json.loads(line)["dev"]["spearman"], 6), flush=True)


def run_all():
    check(not RUNS.exists(), "replay requires a fresh workspace")
    clock = time.perf_counter()
    queue(["zero", "cal", "gc", *HL])
    with ThreadPoolExecutor(max_workers=4) as exe:
        list(
            exe.map(
                queue,
                [
                    list(ML),
                    list(NN)[:6],
                    ["nncnn3", "nncnn2long"],
                    ["nncnn7", "nncnn2"],
                ],
            )
        )
    print("end-to-end replay seconds (fits)", time.perf_counter() - clock)


def read_runs():
    history = {}
    for name, parent in PARENTS.items():
        folder = RUNS / name
        record = json.loads((folder / "result.json").read_text())
        check(record["name"] == name and record.get("parent") == parent, "wrong parent")
        check(
            record["dev_sha256"] == sha(folder / "dev.npy"), "dev predictions changed"
        )
        check(record["state_sha256"] == sha(folder / "fit.pkl"), "fit changed")
        history[name] = record
    return history


def winners(history):
    def best(names):
        return max(names, key=lambda name: history[name]["dev"]["spearman"])

    return dict(
        hl=best(HL),
        ml=best(ML),
        nn=best(NN),
        plain_ml=best([n for n in ML if ML[n][0] != "patch"]),
        cnn=best([n for n in NN if NN[n][0] == "raw"]),
        mlp=best([n for n in NN if NN[n][0] != "raw"]),
    )


def assert_locked_inputs():
    lock = json.loads((ROOT / "freeze.json").read_text())
    for path, digest in lock["sha256"].items():
        check(sha(path) == digest, "changed after freeze: " + path)
    return lock


def freeze():
    check(not (ROOT / "freeze.json").exists(), "already frozen")
    manifest = read_runs()
    check(sha("results/split.json") == sha(ROOT / "audit.json"), "wrong split")
    check(
        sha("results/leakage.json") == sha(ROOT / "leakage.json"), "wrong leakage audit"
    )
    check(
        sha("zero.py")
        == "c8d74d8af8259ae3025df41e0f0af2728c8e1b5de705d694318ec06652f748e4",
        "prior changed",
    )
    selections = winners(manifest)
    names = list(dict.fromkeys(["zero", "cal", "gc", *selections.values(), "mlsame"]))
    prior = Path("results/freeze.json")
    if prior.exists():
        old = json.loads(prior.read_text())
        check(old["selections"] == selections, "replay changed selection")
        for path in CODE:
            check(
                sha(path) == old["sha256"][path],
                "use recorded code for replay: " + path,
            )
    # Preflight the deployed models on dev via serialized parameters.
    import policy
    import pickle
    from bench import visible
    from data import rc

    seqs, _ = visible("dev")
    replay = {}
    for name in names:
        path = RUNS / name
        params = pickle.loads((path / "fit.pkl").read_bytes())  # locally generated only
        p = np.load(path / "dev.npy")
        z = policy.predict(name, params, seqs)
        again = policy.predict(name, params, [rc(s) for s in seqs[:40]])
        solo = np.array([policy.predict(name, params, [s])[0] for s in seqs[:8]])
        err = max(abs(z - p).max(), abs(again - p[:40]).max(), abs(solo - p[:8]).max())
        check(err < 2e-5, f"replay/strand check failed for {name}: {err}")
        replay[name] = float(err)
    dump(ROOT / "development.json", manifest)
    paths = CODE + [
        "results/split.json",
        "results/leakage.json",
        "local/development.json",
        "local/train.json",
        "local/dev.json",
    ]
    paths += [str(RUNS / name / f) for name in names for f in ("fit.pkl", "dev.npy")]
    lock = dict(
        selections=selections,
        contestants=names,
        dev_replay_max_error=replay,
        sha256={f: sha(f) for f in paths},
        resamples=2000,
        bootstrap_seed=1362209,
    )
    dump(ROOT / "freeze.json", lock)
    print(selections)


if __name__ == "__main__":
    {"fit": run_all, "freeze": freeze}[sys.argv[1]]()
