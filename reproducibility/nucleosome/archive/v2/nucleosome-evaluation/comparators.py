"""Eighteen pre-specified alternatives. Only dev determines the four winners."""
from shared import A, R, S, cohort, dev, dump, measure, save, use, visible
import sys

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR
import torch
import torch.nn as nn

use(S)
import policy
sys.path.append(str(A))
from rounds.r30 import specs

SEED = 13622
GRID = {
    "ridge100": ("ridge", 100),
    "ridge1000": ("ridge", 1000),
    "ridge3000": ("ridge", 3000),
    "svr005": ("svr", .05),
    "svr025": ("svr", .25),
    "svr100": ("svr", 1.),
    "boost": ("boost", None),
    "mlp32": ("mlp", ((32,), .5, .002, 35)),
    "mlp64": ("mlp", ((64, 16), .35, .002, 20)),
}


def describe(rep, seqs):
    if rep == "F":
        x = specs[1].design(seqs)[0]
        assert x.shape[1] == 219
        return x
    assert rep == "P"
    code = np.frombuffer("".join(seqs).encode(), np.uint8).reshape(-1, 150)
    ramp = np.linspace(-1., 1., 150)
    ends = np.r_[-np.ones(25), np.zeros(100), np.ones(25)]
    out = [policy.describe("patch", seqs), policy.gc(seqs)]
    for a,b in [(65,84), (67,71)]:
        sign = (code == a).astype(float) - (code == b)
        out += [(sign*w).mean(1) for w in (ramp, ends)]
    return np.column_stack(out)


class Dense:
    """Stage-one MLP training recipe on a supplied numeric matrix."""
    def __init__(self, spec):
        self.spec = spec

    def fit(self, x, y):
        hidden, dropout, rate, epochs = self.spec
        torch.set_num_threads(1)
        torch.use_deterministic_algorithms(True)
        torch.manual_seed(SEED)
        x = x.astype("float32")
        self.mean, self.sd = x.mean(0), np.maximum(x.std(0), 1e-6)
        x = torch.from_numpy((x-self.mean)/self.sd)
        self.mu, self.scale = float(y.mean()), float(y.std())
        target = torch.as_tensor((y-self.mu)/self.scale, dtype=torch.float32)
        layers, width = [], x.shape[1]
        for h in hidden:
            layers.extend([nn.Linear(width, h), nn.GELU(), nn.Dropout(dropout)])
            width = h
        self.net = nn.Sequential(*layers, nn.Linear(width,1))
        opt = torch.optim.AdamW(self.net.parameters(), lr=rate, weight_decay=.01)
        for _ in range(epochs):
            for batch in torch.randperm(len(x)).split(128):
                opt.zero_grad(set_to_none=True)
                (self.net(x[batch]).flatten()-target[batch]).square().mean().backward()
                opt.step()
        self.net.eval()
        return self

    @torch.no_grad()
    def predict(self, x):
        z = torch.from_numpy((x.astype("float32")-self.mean)/self.sd)
        p = torch.cat([self.net(chunk).flatten() for chunk in z.split(256)])
        return p.numpy().astype(float)*self.scale + self.mu


def estimator(kind, arg):
    if kind == "mlp":
        return Dense(arg)
    if kind == "ridge":
        model = Ridge(alpha=arg, solver="cholesky")
    elif kind == "svr":
        model = SVR(C=arg, gamma="scale", epsilon=.1, cache_size=640)
    else:
        assert kind == "boost"
        model = HistGradientBoostingRegressor(
            max_iter=150, learning_rate=.05, max_leaf_nodes=9,
            min_samples_leaf=45, l2_regularization=5, early_stopping=False,
            random_state=SEED)
    return make_pipeline(StandardScaler(), model)


def run(rep):
    train, y = visible("train")
    valid, target = visible("dev")
    x, ft = measure(describe, rep, train)
    u, fd = measure(describe, rep, valid)
    report = dict(features=x.shape[1], train_features=ft, dev_features=fd, fits={}, selected={})
    models = {}
    for label, (kind, arg) in GRID.items():
        name = rep + "_" + label
        model, fit = measure(estimator(kind, arg).fit, x, y)
        pred, inf = measure(model.predict, u)
        stats = dev(pred, target)
        report["fits"][name] = dict(dev=stats, fit=fit, dev_inference=inf)
        models[name] = model
        print(name, stats, flush=True)
    for group in ["classic", "mlp"]:
        keys = [k for k in models if ("_mlp" in k) == (group=="mlp")]
        best = min(keys, key=lambda k: (-report["fits"][k]["dev"]["spearman"], k))
        report["selected"][group] = best
    dump(R / f"{rep}.json", report)
    z, report["test_features"] = measure(describe, rep, [r[0] for r in cohort("test")])
    for key in report["selected"].values():
        output, cost = measure(models[key].predict, z)
        save(key, output)
        report["fits"][key]["test_inference"] = cost
    dump(R / f"{rep}.json", report)


if __name__ == "__main__":
    run(sys.argv[1])
