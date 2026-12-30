"""Frozen A entry points. No file input at inference. Never adjust predictions between examples."""

from pathlib import Path
import hashlib, json
from threadpoolctl import threadpool_limits
import numpy as np
import learn
from rounds.r30 import specs

ID = "30b"
SPEC = specs[1]


def verify():
    root = Path(__file__).resolve().parent
    lock = json.loads((root / "frozen.json").read_text())
    if lock["winner"] != ID:
        raise ValueError("Unexpected policy identity")
    for file, digest in lock["sha256"].items():
        if hashlib.sha256((root / file).read_bytes()).hexdigest() != digest:
            raise ValueError("Changed artifact " + file)


def fit(seqs, y):
    verify()
    y = np.asarray(y, dtype=float)
    if y.shape != (len(seqs),) or not np.isfinite(y).all():
        raise ValueError("Invalid training labels")
    with threadpool_limits(limits=1):
        x, p = SPEC.design(seqs)
        return learn.train(SPEC, x, y, p)[0]


def predict(model, seqs):
    with threadpool_limits(limits=1):
        return learn.predict(SPEC, model, SPEC.design(seqs)[0])


def fit_locked():
    from metrics import cohort

    s, _, y = cohort("train")
    return fit(s, y)
