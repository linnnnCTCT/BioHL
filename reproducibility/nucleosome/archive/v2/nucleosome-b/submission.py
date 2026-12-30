"""Frozen, CPU-only prediction entry point. Train locally, never serialize the fit."""

import copy
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits
from candidates import PLANS
from core import encode
from metrics import load, metrics, digest
from prepare import key

CANDIDATE = "30b"


def verify():
    selection = json.loads(Path("freeze.json").read_text())
    if selection["candidate"] != CANDIDATE:
        raise RuntimeError("Unexpected frozen ID")
    for file, expected in {
        **selection["sha256"],
        **json.loads(Path("fingerprint.json").read_text()),
    }.items():
        if digest(file) != expected:
            raise RuntimeError("Source digest failed for " + file)


def fit():
    """Fit the frozen estimator on the pinned training partition."""
    verify()
    x, y, _, _ = load("train")
    with threadpool_limits(limits=1):
        return copy.deepcopy(PLANS[CANDIDATE][1]).fit(x, y)


def predict(model, sequences):
    """Return one fitted LogRatio_Counts estimate per input in the original order."""
    seq = list(sequences)
    if any(
        not isinstance(s, str) or len(s) != 150 or set(s) - set("ACGT") for s in seq
    ):
        raise ValueError("Expected uppercase ACGT sequences of length 150")
    if not seq:
        return np.empty(0, dtype=float)
    with threadpool_limits(limits=1):
        return model.predict(encode([key(s) for s in seq]))


def check_dev():
    """The only command-line operation reports aggregate dev metrics."""
    model = fit()
    x, y, _, _ = load("dev")
    seq = [
        bytes(row).decode("ascii") for row in np.frombuffer(b"ACGT", dtype=np.uint8)[x]
    ]
    stats = metrics(y, predict(model, seq))
    original = json.loads(Path("records/30b.json").read_text())["evaluations"][-1]
    if any(abs(val - original[k]) > 1.0e-8 for k, val in stats.items()):
        raise RuntimeError("Dev replay disagrees")
    print(json.dumps(stats, sort_keys=True))


if __name__ == "__main__":
    check_dev()
