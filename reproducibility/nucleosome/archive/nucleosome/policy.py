"""One-sequence policies. No metadata, inter-query state or test statistics."""

import numpy as np
from zero import score
import observations as obs

SEED = 13622


def prior(seqs):
    return np.array([score(s) for s in seqs])


def gc(seqs):
    return np.array([(s.count("G") + s.count("C")) / len(s) for s in seqs])


def table_fit(seqs, y):
    g, k = obs.coarse(seqs)
    # Smooth over GC count and shrink toward the run-blind marginal.
    w = np.exp(-0.5 * ((np.arange(151)[:, None] - g[None, :]) / 3.5) ** 2)
    base = (w @ y + 5 * y.mean()) / (w.sum(axis=1) + 5)
    t = np.column_stack(
        [
            (w[:, k == j] @ y[k == j] + 75 * base) / (w[:, k == j].sum(axis=1) + 75)
            for j in range(6)
        ]
    )
    return dict(table=t), dict(
        fitted=t.size,
        width=3.5,
        prior_strength=75,
        marginal_strength=5,
        observed_cells=len(set(zip(g, k))),
    )


def linear(x, y, alpha):
    mu, sd = x.mean(axis=0), x.std(axis=0)
    sd[sd < 1e-10] = 1.0
    z = (x - mu) / sd
    b = np.linalg.solve(z.T @ z + np.eye(z.shape[1]) * alpha, z.T @ (y - y.mean()))
    # Fold train-only scale into the final linear map.
    beta = b / sd
    return dict(slope=beta, offset=y.mean() - mu @ beta), dict(
        fitted=1 + len(b), normalization=2 * len(b), alpha=alpha
    )


def describe(name, seqs):
    if name in ("mechanics", "compact"):
        return obs.shape(seqs, phased=name == "mechanics")
    if name in ("pairs", "triples", "bag"):
        w = obs.words(seqs, (2,) if name == "pairs" else (2, 3))
        return w if name == "bag" else np.column_stack([obs.shape(seqs, False), w])
    if name == "edge":
        return obs.words(seqs, (2, 3), edges=20)
    if name in ("patch", "ranks", "lean"):
        sh = obs.shape(seqs, False)
        sizes = (3,) if name == "lean" else (2, 3)
        return np.column_stack([obs.words(seqs, sizes), sh[:, [1, 3, 4, 11, 14]]])
    raise KeyError(name)


def fit(name, seqs, y):
    if name.startswith(("ml", "nn")):
        import controls

        trainer = controls.classical if name.startswith("ml") else controls.neural
        return trainer(name, seqs, y, SEED)
    if name == "zero":
        return {}, {"fitted": 0}
    if name in ("cal", "gc"):
        x = prior(seqs) if name == "cal" else gc(seqs)
        line = np.polyfit(x, y, 1)
        return dict(line=line), dict(fitted=2, line=line.tolist())
    if name == "table":
        return table_fit(seqs, y)
    if name == "ranks":
        from scipy.stats import rankdata

        x = describe(name, seqs)
        rule, meta = linear(x, rankdata(y) / len(y), 100.0)
        p = x @ rule["slope"] + rule["offset"]
        a, b = np.polyfit(p, y, 1)
        rule["slope"] *= a
        rule["offset"] = rule["offset"] * a + b
        meta.update(calibration=[float(a), float(b)], extra_fit=2)
        return rule, meta
    return linear(describe(name, seqs), y, 100.0)


def predict(name, params, seqs):
    if name.startswith(("ml", "nn")):
        import controls

        return controls.predict(name, params, seqs)
    if name == "zero":
        return prior(seqs)
    if name in ("cal", "gc"):
        return np.polyval(params["line"], prior(seqs) if name == "cal" else gc(seqs))
    if name == "table":
        return params["table"][obs.coarse(seqs)]
    return describe(name, seqs) @ params["slope"] + params["offset"]
