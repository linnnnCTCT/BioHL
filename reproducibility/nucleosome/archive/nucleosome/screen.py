"""Exploratory residual probes limited to training and development."""

import numpy as np
from scipy.stats import spearmanr
from bench import visible
import observations as obs
import policy


def spearman(x, e):
    return np.array([spearmanr(f, e).statistic for f in x.T])


def probes():
    train, y = visible("train")
    params, _ = policy.fit("bag", train, y)
    for part in ("train", "dev"):
        s, t = visible(part)
        x = obs.encode(s)
        g = obs.counts(x)
        r = t - np.polyval(np.polyfit(g.mean(1), t, 1), g.mean(1))
        windows = (g + g[:, ::-1]).reshape(len(g), 30, 5).sum(axis=2)[:, :15]
        pairs = obs.words(s, [2])
        print(part, "GC residuals, folded windows", spearman(windows, r).round(3))
        print("pooled pairs", spearman(pairs, r).round(3))
        e = t - policy.predict("bag", params, s)
        print("bag residuals, folded windows", spearman(windows, e).round(3))
        centered = g - g.mean(axis=1, keepdims=True)
        lag = np.column_stack(
            [(centered[:, k:] * centered[:, :-k]).sum(axis=1) for k in range(3, 24)]
        )
        print("bag, GC lags 3..23", spearman(lag, e).round(3))
        for width in (5, 20, 50):
            ends = obs.words(s, [2], width)[:, 10:] - pairs * (2 * width / 149)
            print("bag, edge contrast", width, spearman(ends, e).round(3))
        print("bag residual shape", spearman(obs.shape(s, False), e).round(3))
        print(
            "bag residuals vs pred deciles",
            [
                round(float(e[j].mean()), 3)
                for j in np.array_split(np.argsort(t - e), 10)
            ],
        )


if __name__ == "__main__":
    probes()
