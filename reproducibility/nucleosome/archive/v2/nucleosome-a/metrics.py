"""Immutable grouped split and scoring rule."""

from pathlib import Path
import json, hashlib
import numpy as np
from scipy.stats import rankdata


def cohort(name):
    if name not in ("train", "dev"):
        raise ValueError("Partition not authorized")
    path = Path("local", name + ".tsv")
    info = json.loads(Path("data-lock.json").read_text())[name]
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != info["sha256"]:
        raise ValueError("Cohort mismatch")
    s, c, g, y = zip(*(line.split("\t") for line in raw.decode().splitlines()))
    return list(s), np.array(c, int), np.array(y, float)


def assign(chrom):
    keys, n = np.unique(chrom, return_counts=True)
    load = np.zeros(3, int)
    labels = np.empty(len(chrom), int)
    for size, key in sorted(zip(-n, keys)):
        group = int(np.argmin(load))
        labels[chrom == key] = group
        load[group] -= size
    return labels


def scores(y, p):
    if y.shape != p.shape or not np.isfinite(p).all() or p.std() < 1e-12:
        raise ValueError("Invalid fit")
    return dict(
        rho=float(np.corrcoef(rankdata(p), rankdata(y))[0, 1]),
        pearson=float(np.corrcoef(p, y)[0, 1]),
        rmse=float(np.mean((p - y) ** 2) ** 0.5),
    )


def combine(folds, dev):
    mean = {k: float(np.mean([s[k] for s in folds])) for k in dev}
    return dict(cv=mean, dev=dev, folds=folds, S=(mean["rho"] + dev["rho"]) / 2)


def order(record):
    return (-record["S"], record["scalars"], record["id"])
