"""Primary metrics for development and the single locked test."""

import numpy as np
from scipy.stats import rankdata


def corr(x, y):
    x = x - x.mean(axis=0)
    y = y - y.mean(axis=0)
    return (x * y).sum(axis=0) / np.sqrt((x * x).sum(axis=0) * (y * y).sum(axis=0))


def matrix(y, preds):
    y = np.asarray(y, dtype=np.float64).reshape(-1, 1)
    preds = np.asarray(preds, dtype=np.float64).reshape(len(y), -1)
    err = preds - y
    return np.array(
        [
            corr(rankdata(y, axis=0), rankdata(preds, axis=0)),
            corr(y, preds),
            np.sqrt(np.mean(err**2, axis=0)),
            np.mean(abs(err), axis=0),
        ]
    ).T


KEYS = ["spearman", "pearson", "rmse", "mae"]


def metrics(y, p):
    return dict(zip(KEYS, matrix(y, p)[0].tolist()))


def contrast(y, before, after):
    """Decile-scale diagnostic, not a new optimization target."""
    true = rankdata(y)
    a, b = [abs(rankdata(p) - true) / len(y) for p in (before, after)]
    return dict(
        fixed=int(((a >= 0.25) & (b < 0.25)).sum()),
        broken=int(((a < 0.25) & (b >= 0.25)).sum()),
        still_large=int(((a >= 0.25) & (b >= 0.25)).sum()),
        rank_error_down=int((b < a).sum()),
        rank_error_up=int((b > a).sum()),
    )
