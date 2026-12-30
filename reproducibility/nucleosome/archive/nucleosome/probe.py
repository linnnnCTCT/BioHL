"""Replay development mistakes and matched successes without printing sequences."""

import sys
import numpy as np
from scipy.stats import rankdata, spearmanr
from bench import visible
from zero import components

if __name__ == "__main__":
    s, y = visible("dev")
    features = np.array([components(x) for x in s])
    rank = lambda x: rankdata(x) / len(x)
    target = rank(y)
    names = sys.argv[1:] or ["zero", "gc"]
    preds = [np.load("local/runs/" + name + "/dev.npy") for name in names]
    errors = np.column_stack([rank(z) - target for z in preds])
    signals = np.column_stack([features, target, errors])
    print(
        "Group size, mean components, mean target percentile, mean signed rank errors"
    )
    threshold = np.quantile(features[:, 1], 0.10)
    heavy = features[:, 1] <= threshold
    for m in [
        heavy,
        heavy & (errors[:, 0] < -0.25),
        heavy & (abs(errors[:, 0]) < 0.10),
        features[:, 2] >= np.quantile(features[:, 2], 0.90),
    ]:
        print(m.sum(), np.round(signals[m].mean(axis=0), 4))
    wrong = np.flatnonzero(heavy & (errors.max(axis=1) <= -0.25))
    good = np.flatnonzero(heavy & (abs(errors).max(axis=1) <= 0.10))
    print("common underestimates and common successes", len(wrong), len(good))
    if len(wrong) and len(good):
        ds = ((features[wrong, None] - features[None, good]) ** 2).sum(axis=2)
        a, b = np.unravel_index(ds.argmin(), ds.shape)
        print("nearest pair (local replay only)", wrong[a], good[b])
        print(np.round(signals[[wrong[a], good[b]]], 4))
    for name, pred in zip(names, preds):
        print(
            name,
            "heavy rho",
            round(spearmanr(y[heavy], pred[heavy]).statistic, 5),
            "other rho",
            round(spearmanr(y[~heavy], pred[~heavy]).statistic, 5),
        )
