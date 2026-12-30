"""Frozen validation definitions."""

import csv
import json
from pathlib import Path
import hashlib
import numpy as np
from scipy.stats import rankdata
from core import encode


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(role):
    if role not in ("train", "dev"):
        raise ValueError("Partition outside author access")
    source = Path(".local") / (role + ".tsv")
    if (
        digest(source)
        != json.loads(Path("partitions.json").read_text())[role]["data_sha256"]
    ):
        raise ValueError("Data changed")
    with source.open() as f:
        seq, chrom, group, y = zip(*csv.reader(f, delimiter="\t"))
    return encode(seq), np.array(y, float), np.array(chrom, int), np.array(group, int)


def folds(c, g):
    counts = np.bincount(c)
    sizes = np.zeros(3, int)
    fold = np.full(len(c), -1)
    for i in sorted(np.unique(c), key=lambda j: (-counts[j], j)):
        f = sizes.argmin()
        fold[c == i] = f
        sizes[f] += counts[i]
    for j in range(3):
        valid = fold == j
        assert not set(g[valid]).intersection(g[~valid])
        yield valid


def metrics(y, p):
    if p.shape != y.shape or not np.all(np.isfinite(p)) or np.ptp(p) == 0:
        raise ValueError("Invalid prediction")
    r = np.corrcoef(rankdata(y), rankdata(p))[0, 1]
    return dict(
        spearman=float(r),
        pearson=float(np.corrcoef(y, p)[0, 1]),
        rmse=float(np.mean((y - p) ** 2) ** 0.5),
    )


def summarize(out):
    cv = np.mean([r["spearman"] for r in out[:3]])
    return dict(
        cv=float(cv),
        dev=out[3]["spearman"],
        score=float((2 * cv + out[3]["spearman"]) / 3),
    )


def best(rows):
    high = max(r["score"] for r in rows)
    return min(
        (r for r in rows if r["score"] >= high - 1e-9),
        key=lambda r: (-r["cv"], r["id"]),
    )
