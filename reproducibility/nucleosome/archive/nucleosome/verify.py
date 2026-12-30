"""Independent scalar arithmetic for all dev and test point estimates.

No scipy, metrics module, policy or fitting code. The public integrity-only mode
needs just the standard library. Raw arrays stay in the user's local rerun.
"""

from pathlib import Path
from math import sqrt, fsum
from itertools import groupby
from statistics import mean
from hashlib import sha256
import json
import sys

ROOT = Path("local")
KEYS = ["spearman", "pearson", "rmse", "mae"]


def read(path):
    return json.loads(Path(path).read_text())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def ranks(v):
    result = [None] * len(v)
    n = 0
    for _, it in groupby(sorted(range(len(v)), key=v.__getitem__), key=v.__getitem__):
        ix = list(it)
        for i in ix:
            result[i] = n + (len(ix) + 1) / 2
        n += len(ix)
    return result


def product(x, y):
    return fsum(a * b for a, b in zip(x, y, strict=True))


def corr(x, y):
    a, b = mean(x), mean(y)
    u = [t - a for t in x]
    v = [t - b for t in y]
    return product(u, v) / sqrt(product(u, u) * product(v, v))


def manual(x, y):
    err = [abs(a - b) for a, b in zip(x, y, strict=True)]
    return dict(
        zip(
            KEYS,
            (
                corr(ranks(x), ranks(y)),
                corr(x, y),
                sqrt(product(err, err) / len(x)),
                mean(err),
            ),
        )
    )


def compare(expected, actual):
    return max(abs(actual[k] - expected[k]) for k in KEYS)


def dev_check():
    import numpy as np

    y = read(ROOT / "dev.json")["y"]
    worst = 0.0
    count = 0
    old = Path("results/development.json")
    original = read(old) if old.exists() else None
    for path in sorted((ROOT / "runs").glob("*/result.json")):
        row = read(path)
        v = np.load(path.parent / "dev.npy").tolist()
        score = manual(y, v)
        worst = max(worst, compare(row["dev"], score))
        if original:
            require(
                compare(original[row["name"]]["dev"], score) < 1e-5,
                "development replay mismatch",
            )
        count += 1
    require(count == 33 and worst < 1e-11, "independent development metric mismatch")
    return dict(dev_models=count, dev_max_abs_error=worst)


def test_check():
    import numpy as np

    result = read(ROOT / "test_result.json")
    lock = read(ROOT / "freeze.json")
    require(result["freeze_sha256"] == digest(ROOT / "freeze.json"), "wrong freeze")
    for k, f in [
        ("labels", "joint_target.npy"),
        ("predictions", "joint_predictions.npy"),
    ]:
        require(digest(ROOT / f) == result[k + "_sha256"], "changed " + k)
    y = np.load(ROOT / "joint_target.npy").tolist()
    p = np.load(ROOT / "joint_predictions.npy")
    chrom = [row.split("\t")[1] for row in (ROOT / "test.tsv").read_text().splitlines()]
    worst = 0.0
    for i, name in enumerate(lock["contestants"]):
        values = p[:, i].tolist()
        gap = compare(result["points"][name], manual(y, values))
        worst = max(worst, gap)
        for c, item in result["by_chromosome"].items():
            idx = [i for i, k in enumerate(chrom) if k == c]
            gap = compare(
                item["points"][name],
                manual([y[j] for j in idx], [values[j] for j in idx]),
            )
            worst = max(worst, gap)
    require(worst < 1e-11, "independent test metric mismatch")
    prior = Path("results/test.json")
    if prior.exists():
        for name, row in read(prior)["points"].items():
            require(compare(row, result["points"][name]) < 1e-5, "test replay mismatch")
    return dict(
        test_max_abs_error=worst,
        test_models=p.shape[1],
        test_chromosomes=len(set(chrom)),
    )


def public():
    files = Path("SHA256SUMS").read_text().splitlines()
    for line in files:
        code, path = line.split("  ", 1)
        require(digest(path) == code, "file integrity mismatch: " + path)
    lock = read("results/freeze.json")
    for name, sha in lock["sha256"].items():
        if not name.startswith("local/"):
            require(digest(name) == sha, "changed frozen file: " + name)
    require(
        lock["sha256"]["local/development.json"] == digest("results/development.json"),
        "dev table changed",
    )
    result = read("results/test.json")
    require(
        result["freeze_sha256"] == digest("results/freeze.json"),
        "test result links to wrong freeze",
    )
    require(sorted(lock["contestants"]) == sorted(result["points"]), "roster changed")
    split = read("results/split.json")["partitions"]["test"]
    require(
        split["n"] == result["n"] and split["blocks"] == result["blocks"],
        "wrong cohort",
    )
    hl = result["points"][lock["selections"]["hl"]]["spearman"]
    for key, row in result["hl_minus"].items():
        expected = hl - result["points"][key]["spearman"]
        require(abs(expected - row["delta"]) < 1e-12, "paired difference mismatch")
    print(
        f"{len(files)} file hashes and public summary links OK. No row data in this mode."
    )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        public()
    elif sys.argv[1:] == ["--dev"]:
        print(dev_check())
    elif sys.argv[1:] == ["--local"]:
        summary = {**dev_check(), **test_check()}
        (ROOT / "independent.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(summary)
    else:
        raise SystemExit("usage: python verify.py [--dev|--local]")
