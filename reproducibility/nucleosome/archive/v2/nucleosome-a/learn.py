"""Small, explicit fitting programs. No data access or evaluation logic."""

from dataclasses import dataclass
import numpy as np
from scipy.linalg import solve
from features import DNA, cols

SEED = 13622
PATCH = "word2 word3 patch5"


@dataclass
class Spec:
    idea: str
    blocks: str
    alpha: float = 100
    fit: str = "ridge"

    def design(self, seqs):
        dna = DNA(seqs)
        items = self.blocks.split()
        values = [dna.block(key.split(":")[0]) for key in items]
        penalty = np.concatenate(
            [
                np.full(
                    v.shape[1], float(key.split(":")[1]) if ":" in key else self.alpha
                )
                for v, key in zip(values, items)
            ]
        )
        return cols(*values), penalty


def ridge(x, y, p, weight=None):
    center = x.mean(0)
    sd = x.std(0)
    sd[sd < 1e-9] = 1.0
    z = (x - center) / sd
    zt = z.T if weight is None else z.T * weight
    avg = np.average(y, weights=weight)
    if weight is not None:
        center = np.average(x, axis=0, weights=weight)
        z = (x - center) / sd
        zt = z.T * weight
    xx = zt @ z
    xx.flat[:: 1 + len(xx)] += p
    beta = solve(xx, zt @ (y - avg), assume_a="pos", check_finite=False) / sd
    return beta, avg - center @ beta


def affine(rule, x):
    return x @ rule[0] + rule[1]


def train(spec, x, y, p):
    if spec.fit in ("dual_target", "dual_slope", "support"):
        return blend(x, y, p, spec.fit)
    if spec.fit in ("leverage", "honest", "twoview"):
        return residual_check(x, y, p, spec.fit)
    if spec.fit in ("mtree", "vtree", "regions"):
        return model_tree(x, y, p, spec.fit)
    if spec.fit in ("student", "fgls", "mixture"):
        return noisy(x, y, p, spec.fit)
    if spec.fit in ("pcr", "pls", "group_eb"):
        return spectral(x, y, p, spec.fit)
    if spec.fit.startswith("res_"):
        return residual(x, y, p, spec.fit)
    if spec.fit in ("pairwise", "qrank", "qrobust"):
        return ordered(x, y, p, spec.fit)
    if spec.fit in ("sections", "nystrom", "second"):
        return sections(x, y, p, spec.fit)
    if spec.fit in ("experts", "vary"):
        return local_rules(x, y, p, spec.fit)
    if spec.fit in ("cdf", "gaussian", "huber"):
        return robust(x, y, p, spec.fit), len(p) + 1
    if spec.fit == "extra":
        from sklearn.ensemble import ExtraTreesRegressor

        m = ExtraTreesRegressor(
            n_estimators=128,
            min_samples_leaf=8,
            max_features=0.8,
            random_state=SEED,
            n_jobs=1,
        ).fit(x, y)
        return m, sum(3 * (t.tree_.node_count // 2) + 1 for t in m.estimators_)
    if spec.fit == "ridge":
        return ridge(x, y, p), x.shape[1] + 1
    raise ValueError(spec.fit)


def predict(spec, rule, x):
    if spec.fit in ("dual_target", "dual_slope", "support"):
        return blend_output(rule, x, spec.fit)
    if spec.fit in ("leverage", "honest", "twoview"):
        return corrected(rule, x)
    if spec.fit in ("mtree", "vtree", "regions"):
        return piecewise(rule, x)
    if spec.fit in ("student", "fgls", "mixture"):
        return affine(rule[1], cols(x, nonlinear(x, rule[0])))
    if spec.fit in ("pcr", "pls", "group_eb"):
        return affine(rule[1], cols(x, nonlinear(x, rule[0])))
    if spec.fit.startswith("res_"):
        return residual_output(rule, x, spec.fit)
    if spec.fit in ("pairwise", "qrank", "qrobust"):
        return affine(rule[1], cols(x, nonlinear(x, rule[0])))
    if spec.fit in ("sections", "nystrom", "second"):
        return affine(rule[1], cols(x, nonlinear(x, rule[0])))
    if spec.fit in ("experts", "vary"):
        return local_predict(rule, x, spec.fit)
    if spec.fit == "extra":
        return rule.predict(x)
    return affine(rule, x)


def robust(x, y, p, kind):
    from scipy.stats import rankdata
    from scipy.special import ndtri

    if kind == "huber":
        rule = ridge(x, y, p)
        for i in range(6):
            r = y - affine(rule, x)
            scale = 1.4826 * np.median(np.abs(r - np.median(r)))
            rule = ridge(
                x, y, p, np.minimum(1.0, 1.345 * scale / np.maximum(np.abs(r), 1e-8))
            )
        return rule
    q = (rankdata(y) - 0.5) / len(y)
    m, b = ridge(x, ndtri(q) if kind == "gaussian" else q, p)
    a, c = np.polyfit(x @ m + b, y, 1)
    return a * m, a * b + c


def local_rules(x, y, p, kind):
    grid = (
        np.array([0.30, 0.40, 0.50])
        if kind == "experts"
        else np.linspace(0.20, 0.60, 11)
    )
    scale = 0.065 if kind == "experts" else 0.047
    w = np.exp(-0.5 * ((x[:, 0, None] - grid) / scale) ** 2)
    rules = []
    for knot, v in zip(grid, w.T):
        design = x if kind == "experts" else cols(x, x[:, 1:] * (x[:, 0, None] - knot))
        pen = p if kind == "experts" else np.r_[p, 8 * p[1:]]
        rules.append(ridge(design, y, pen, v))
    return (grid, scale, rules), len(grid) * (1 + len(rules[0][0]))


def local_predict(rule, x, kind):
    grid, scale, rules = rule
    w = np.exp(-0.5 * ((x[:, 0, None] - grid) / scale) ** 2)
    values = cols(
        *[
            affine(
                r, x if kind == "experts" else cols(x, x[:, 1:] * (x[:, 0, None] - k))
            )
            for k, r in zip(grid, rules)
        ]
    )
    return (values * w).sum(1) / w.sum(1)


def nonlinear(x, state):
    from scipy.spatial.distance import cdist

    mu, sd, cent, transform = state
    z = (x[:, : len(mu)] - mu) / sd
    if cent is None:
        i, j = np.triu_indices(z.shape[1])
        return z[:, i] * z[:, j]
    kernel = np.exp(-cdist(z, cent, "sqeuclidean") / len(mu))
    return kernel if transform is None else kernel @ transform


def sections(x, y, p, kind):
    from scipy.spatial.distance import cdist

    dim = {"sections": 3, "nystrom": 21, "second": 8}[kind]
    mu = x[:, :dim].mean(0)
    sd = np.maximum(x[:, :dim].std(0), 1e-6)
    z = (x[:, :dim] - mu) / sd
    n = 2 * dim
    cent = trans = None
    if kind != "second":
        ids = np.random.default_rng(SEED).choice(len(y), 160, replace=False)
        cent = z[ids]
        n += cent.size
        if kind == "nystrom":
            ker = np.exp(-cdist(cent, cent, "sqeuclidean") / dim)
            w, v = np.linalg.eigh(ker)
            trans = v[:, ::-1][:, :55] / np.sqrt(w[::-1][:55] + 0.02)
            n += trans.size
    state = mu, sd, cent, trans
    b = nonlinear(x, state)
    model = ridge(cols(x, b), y, np.r_[p, np.full(b.shape[1], 20 * b.shape[1])])
    return (state, model), n + len(model[0]) + 1


def ordered(x, y, p, kind):
    state = (x[:, :8].mean(0), np.maximum(x[:, :8].std(0), 1e-6), None, None)
    b = nonlinear(x, state)
    u = cols(x, b)
    penalties = np.r_[p, np.full(b.shape[1], 20 * b.shape[1])]
    if kind == "pairwise":
        rng = np.random.default_rng(SEED)
        a, c = rng.integers(len(y), size=(2, 6 * len(y)))
        diff = u[a] - u[c]
        signs = np.sign(y[a] - y[c])
        slope, _ = ridge(diff, signs, penalties * 6)
        scale, offset = np.polyfit(u @ slope, y, 1)
        model = (scale * slope, offset)
    else:
        model = robust(u, y, penalties, "cdf" if kind == "qrank" else "huber")
    return (state, model), 17 + len(model[0])


def residual(x, y, p, kind):
    model, n = ordered(x, y, p, "qrobust")
    r = y - affine(model[1], cols(x, nonlinear(x, model[0])))
    if kind == "res_tree":
        from sklearn.ensemble import ExtraTreesRegressor

        tree = ExtraTreesRegressor(
            n_estimators=50,
            min_samples_leaf=130,
            max_features=12,
            max_depth=5,
            random_state=SEED,
            n_jobs=1,
        ).fit(x, r)
        return (model, tree), n + sum(
            1 + 3 * (v.tree_.node_count // 2) for v in tree.estimators_
        )
    if kind == "res_bin":
        rules = []
        for j in range(8):
            cuts = np.unique(np.quantile(x[:, j], np.arange(1, 12) / 12))
            idx = np.searchsorted(cuts, x[:, j])
            z = np.bincount(idx, weights=r) / (np.bincount(idx) + 900)
            rules.append((cuts, z))
            r -= z[idx]
            n += cuts.size + z.size
        return (model, rules), n
    mu, sd = model[0][:2]
    z = (x[:, :8] - mu) / sd
    cent = z[np.random.default_rng(SEED).choice(len(x), 128, replace=False)]
    basis = nonlinear(x, (mu, sd, cent, None))
    strength = (basis.T @ r) / (basis.sum(0) + 120.0)
    return (model, (cent, strength)), n + cent.size + strength.size


def residual_output(rule, x, kind):
    model, extra = rule
    y = affine(model[1], cols(x, nonlinear(x, model[0])))
    if kind == "res_tree":
        return y + extra.predict(x)
    if kind == "res_bin":
        for j, (cuts, values) in enumerate(extra):
            y += values[np.searchsorted(cuts, x[:, j])]
        return y
    cent, strength = extra
    weights = nonlinear(x, (*model[0][:2], cent, None))
    return y + (weights @ strength) / (0.5 + weights.sum(1))


def spectral(x, y, p, kind):
    state = (x[:, :8].mean(0), np.maximum(x[:, :8].std(0), 1e-6), None, None)
    b = nonlinear(x, state)
    u = cols(x, b)
    base = np.r_[p, np.full(b.shape[1], 20 * b.shape[1])]
    mu = u.mean(0)
    sd = u.std(0)
    sd[sd < 1e-9] = 1.0
    scale = sd * np.sqrt(base / 100)
    z = (u - mu) / scale
    yc = y - y.mean()
    cov = z.T @ z
    rhs = z.T @ yc
    if kind == "pcr":
        vals, basis = np.linalg.eigh(cov)
        keep = vals > len(y) * 0.06
        sel = basis[:, keep]
        beta = sel @ ((sel.T @ rhs) / (vals[keep] + 100))
    elif kind == "pls":
        # Orthogonalized Krylov basis for a scalar response. No gradient updates.
        q = [rhs / np.linalg.norm(rhs)]
        for _ in range(13):
            v = cov @ q[-1]
            a = cols(*q)
            v -= a @ (a.T @ v)
            q.append(v / np.linalg.norm(v))
        a = cols(*q)
        beta = a @ solve(
            a.T @ cov @ a + np.eye(len(q)) * 100, a.T @ rhs, assume_a="pos"
        )
    else:
        precision = np.full(len(base), 100.0)
        for _ in range(5):
            inv = solve(cov + np.diag(precision), np.eye(len(base)), assume_a="pos")
            beta = inv @ rhs
            dof = 1 - precision * np.diag(inv)
            noise = np.sum((yc - z @ beta) ** 2) / (len(y) - dof.sum())
            for group in np.unique(base):
                mask = base == group
                value = (dof[mask].sum() + 1.0) / (
                    np.sum(beta[mask] ** 2) / noise + 0.01
                )
                precision[mask] = np.sqrt(precision[mask] * np.clip(value, 20, 5000))
    coef = beta / scale
    return (state, (coef, y.mean() - mu @ coef)), 17 + len(coef)


def noisy(x, y, p, kind):
    from scipy.special import expit

    state = (x[:, :8].mean(0), np.maximum(x[:, :8].std(0), 1e-6), None, None)
    b = nonlinear(x, state)
    u = cols(x, b)
    penalties = np.r_[p, np.full(b.shape[1], 20 * b.shape[1])]
    rule = ridge(u, y, penalties)
    s = np.mean((y - affine(rule, u)) ** 2)
    prob = 0.1
    high = s * 4
    for _ in range(6):
        e = (y - affine(rule, u)) ** 2
        if kind == "student":
            weights = 6 / (5 + e / s)
            s = np.mean(weights * e)
        elif kind == "fgls":
            v = cols(x[:, :8], b)
            logvar = ridge(v, np.log(e + 0.02), np.full(v.shape[1], 650.0))
            weights = np.exp(-affine(logvar, v).clip(-3, 2))
        else:
            logit = (
                np.log(prob / (1 - prob))
                + 0.5 * np.log(s / high)
                + 0.5 * e * (1 / s - 1 / high)
            )
            w = expit(logit)
            high = np.average(e, weights=w)
            s = np.average(e, weights=1 - w)
            prob = w.mean()
            weights = (1 - w) / s + w / high
        rule = ridge(u, y, penalties, weights / weights.mean())
    return (state, rule), 17 + len(rule[0])


def membership(partition, z):
    kind, gate, order = partition
    if kind == "regions":
        from scipy.spatial.distance import cdist
        from scipy.special import softmax

        return softmax(-cdist(z, gate, "sqeuclidean") / 3.0, axis=1)
    return (gate.apply(z)[:, None] == order[None, :]).astype(float)


def model_tree(x, y, p, kind):
    model, n = ordered(x, y, p, "qrobust")
    mu, sd = model[0][:2]
    z = (x[:, :8] - mu) / sd
    r = y - affine(model[1], cols(x, nonlinear(x, model[0])))
    if kind == "regions":
        from sklearn.cluster import KMeans

        gate = KMeans(8, n_init=3, random_state=SEED).fit(z).cluster_centers_
        order = None
        n += gate.size
    else:
        from sklearn.tree import DecisionTreeRegressor

        gate = DecisionTreeRegressor(
            max_leaf_nodes=8, min_samples_leaf=450, random_state=SEED
        ).fit(z, y if kind == "mtree" else np.abs(r))
        order = np.unique(gate.apply(z))
        n += 2 * (len(order) - 1) + len(order)
    partition = (kind, gate, order)
    w = membership(partition, z)
    # Partial pooling toward the global fit, including the local offset.
    u = cols(np.ones(len(y)), z)
    rules = []
    for a in w.T:
        rules.append(
            solve(
                (u.T * a) @ u + 800 * np.eye(u.shape[1]), u.T @ (r * a), assume_a="pos"
            )
        )
    params = cols(*rules)
    return (model, partition, params), n + params.size


def piecewise(rule, x):
    model, partition, params = rule
    mu, sd = model[0][:2]
    z = (x[:, :8] - mu) / sd
    w = membership(partition, z)
    delta = cols(np.ones(len(x)), z) @ params
    return affine(model[1], cols(x, nonlinear(x, model[0]))) + np.sum(w * delta, 1)


def residual_check(x, y, p, kind):
    from sklearn.ensemble import ExtraTreesRegressor

    model, n = ordered(x, y, p, "qrobust")
    b = nonlinear(x, model[0])
    z = cols(x, b)
    r = y - affine(model[1], z)
    if kind == "leverage":
        sd = z.std(0)
        sd[sd < 1e-9] = 1.0
        u = (z - z.mean(0)) / sd
        pen = np.r_[p, np.full(b.shape[1], 20 * b.shape[1])]
        inv = solve(u.T @ u + np.diag(pen), np.eye(u.shape[1]), assume_a="pos")
        hat = np.sum((u @ inv) * u, axis=1) + 1 / len(y)
        r = r / np.maximum(1 - hat, 0.35)
    if kind == "honest":
        # Internal nuisance folds only, always wholly within the outer training data.
        ids = np.random.default_rng(SEED).permutation(len(y)) % 3
        for j in range(3):
            tr = ids != j
            m, _ = ordered(x[tr], y[tr], p, "qrobust")
            r[~tr] = y[~tr] - affine(m[1], cols(x[~tr], nonlinear(x[~tr], m[0])))
    splits = [slice(None)] if kind != "twoview" else [slice(0, 50), slice(50, None)]
    forest = []
    for view in splits:
        t = ExtraTreesRegressor(
            n_estimators=50,
            min_samples_leaf=130,
            max_features=12,
            max_depth=5,
            random_state=SEED,
            n_jobs=1,
        ).fit(x[:, view], r)
        n += sum(1 + 3 * (v.tree_.node_count // 2) for v in t.estimators_)
        forest.append((view, t))
    return (model, forest), n


def corrected(rule, x):
    model, forest = rule
    r = cols(*[t.predict(x[:, view]) for view, t in forest]).mean(1)
    return affine(model[1], cols(x, nonlinear(x, model[0]))) + r


def blend(x, y, p, kind):
    model, n = residual_check(x, y, p, "twoview")
    if kind == "support":
        mu, sd = model[0][0][:2]
        u = (x[:, :8] - mu) / sd
        cov = np.cov(u.T) + 0.12 * np.eye(8)
        inv = np.linalg.inv(cov)
        dist = np.sum((u @ inv) * u, 1)
        return (model, inv, np.quantile(dist, 0.85)), n + 65
    if kind == "dual_slope":
        other, m = local_rules(x, y, p, "vary")
    else:
        other, m = ordered(x, y, p, "qrank")
    return (model, other), n + m


def blend_output(rule, x, kind):
    model = rule[0]
    a = corrected(model, x)
    if kind == "support":
        mu, sd = model[0][0][:2]
        u = (x[:, :8] - mu) / sd
        strength = 1 / (1 + (np.sum((u @ rule[1]) * u, 1) / rule[2]) ** 2)
        raw = affine(model[0][1], cols(x, nonlinear(x, model[0][0])))
        return raw + strength * (a - raw)
    b = (
        local_predict(rule[1], x, "vary")
        if kind == "dual_slope"
        else affine(rule[1][1], cols(x, nonlinear(x, rule[1][0])))
    )
    return 0.5 * (a + b)
