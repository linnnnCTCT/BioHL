"""Control fits, separated from the non-neural HL path."""

import numpy as np
import observations as obs

# representation, algorithm, regularization or kernel parameter
ML = {
    "ml3": ("tri", "ridge", 100.0),
    "ml4": ("four", "ridge", 1200.0),
    "ml5": ("five", "ridge", 5500.0),
    "mlbag": ("bag", "ridge", 200.0),
    "mlsame": ("patch", "ridge", 100.0),
    "mlreg": ("patch", "ridge", 1500.0),
    "mlrbf": ("patch", "rbf", 0.25),
    "mlsmooth": ("patch", "rbf", 0.05),
    "mlpoly": ("patch", "poly", 0.12),
    "mltree": ("patch", "tree", 150),
}
# representation, hidden sizes, dropout, learning rate, epochs
NN = {
    "nnsmall": ("patch", (8,), 0.1, 0.004, 18),
    "nnwide": ("patch", (48,), 0.35, 0.003, 12),
    "nndeep": ("patch", (48, 16), 0.30, 0.003, 15),
    "nnlong": ("patch", (32,), 0.50, 0.002, 35),
    "nnbag": ("bag", (32,), 0.30, 0.003, 14),
    "nnfour": ("four", (48,), 0.40, 0.003, 12),
    "nncnn3": ("raw", (24,), 0.10, 0.004, 12),
    "nncnn7": ("raw", (32,), 0.15, 0.003, 14),
    "nncnn2": ("raw", (24, 16), 0.15, 0.003, 12),
    "nncnn2long": ("raw", (24, 16), 0.25, 0.002, 22),
}


def features(rep, seqs):
    if rep in ("patch", "bag"):
        from policy import describe

        return describe(rep, seqs)
    if rep == "raw":
        return np.eye(4, dtype=np.float32)[obs.encode(seqs)].transpose(0, 2, 1).copy()
    return obs.words(seqs, [{"tri": 3, "four": 4, "five": 5}[rep]])


def classical(name, seqs, y, seed):
    from sklearn.ensemble import HistGradientBoostingRegressor
    from sklearn.svm import SVR
    from sklearn.linear_model import Ridge
    from sklearn.preprocessing import StandardScaler

    rep, algo, a = ML[name]
    x = features(rep, seqs)
    scaler = StandardScaler().fit(x)
    z = scaler.transform(x)
    p = x.shape[1]
    info = dict(rep=rep, algorithm=algo, scaling=2 * p, features=p)
    if algo == "ridge":
        model = Ridge(alpha=a, solver="cholesky").fit(z, y)
        info.update(fitted=int(model.coef_.size) + 1, alpha=a)
    elif algo == "tree":
        model = HistGradientBoostingRegressor(
            max_iter=a,
            learning_rate=0.05,
            max_leaf_nodes=9,
            min_samples_leaf=45,
            l2_regularization=5.0,
            early_stopping=False,
            random_state=seed,
        ).fit(z, y)
        nodes = [t.nodes for stage in model._predictors for t in stage]
        leaves = sum(int(v["is_leaf"].sum()) for v in nodes)
        info.update(
            fitted=1 + leaves,
            splits=sum(map(len, nodes)) - leaves,
            bin_edges=sum(map(len, model._bin_mapper.bin_thresholds_)),
            structure="baseline + leaf values, splits separate",
            trees=len(nodes),
        )
    else:
        model = SVR(
            kernel=algo, C=a, epsilon=0.10, degree=2, coef0=1.0, cache_size=512
        ).fit(z, y)
        info.update(
            fitted=int(model.dual_coef_.size) + 1,
            support_vectors=len(model.support_),
            C=a,
            gamma=float(model._gamma),
            stored_support_scalars=int(model.support_vectors_.size),
        )
    return dict(scaler=scaler, model=model), info


def network(name, width):
    import torch.nn as nn

    rep, hidden, drop, _, _ = NN[name]
    layers = []
    if rep == "raw":
        for i, h in enumerate(hidden):
            k = 3 if name == "nncnn3" or i else 7
            layers.extend(
                [nn.Conv1d(width, h, k, bias=False), nn.BatchNorm1d(h), nn.GELU()]
            )
            width = h
        layers.extend(
            [
                nn.AdaptiveAvgPool1d(1),
                nn.Flatten(),
                nn.BatchNorm1d(width),
                nn.Dropout(drop),
            ]
        )
    else:
        for h in hidden:
            layers.extend([nn.Linear(width, h), nn.GELU(), nn.Dropout(drop)])
            width = h
    return nn.Sequential(*layers, nn.Linear(width, 1))


def forward(net, x):
    import torch

    if x.ndim == 3:
        # A single tied convolutional network with strand-invariant readout.
        z = net(torch.cat((x, x.flip((1, 2))))).flatten()
        return z.view(2, len(x)).mean(dim=0)
    return net(x).flatten()


def neural(name, seqs, y, seed):
    import torch

    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    torch.manual_seed(seed)
    rep, hidden, drop, rate, epochs = NN[name]
    x = features(rep, seqs).astype("float32")
    params = {}
    if rep != "raw":
        params.update(mean=x.mean(axis=0), sd=np.maximum(x.std(axis=0), 1e-6))
        x = (x - params["mean"]) / params["sd"]
    xt = torch.from_numpy(x)
    net = network(name, x.shape[1])
    optimizer = torch.optim.AdamW(net.parameters(), lr=rate, weight_decay=0.01)
    params.update(ymean=float(y.mean()), ysd=float(y.std()))
    yt = torch.tensor((y - params["ymean"]) / params["ysd"], dtype=torch.float32)
    losses = []
    for _ in range(epochs):
        total = 0.0
        for idx in torch.randperm(len(xt)).split(128):
            optimizer.zero_grad(set_to_none=True)
            loss = (forward(net, xt[idx]) - yt[idx]).square().mean()
            loss.backward()
            optimizer.step()
            total += loss.item() * len(idx)
        losses.append(total / len(xt))
    params.update(
        state={k: v.detach().numpy().copy() for k, v in net.state_dict().items()}
    )
    info = dict(
        fitted=sum(p.numel() for p in net.parameters()),
        buffers=sum(p.numel() for p in net.buffers()),
        normalization=2 + (0 if rep == "raw" else 2 * x.shape[1]),
        rep=rep,
        hidden=hidden,
        dropout=drop,
        lr=rate,
        epochs=epochs,
        seed=seed,
        standardized_online_mse=losses,
    )
    return params, info


def predict(name, params, seqs):
    if name in ML:
        x = features(ML[name][0], seqs)
        return params["model"].predict(params["scaler"].transform(x))
    import torch

    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    rep = NN[name][0]
    x = features(rep, seqs).astype("float32")
    if rep != "raw":
        x = (x - params["mean"]) / params["sd"]
    net = network(name, x.shape[1])
    net.load_state_dict({k: torch.from_numpy(v) for k, v in params["state"].items()})
    net.eval()
    with torch.no_grad():
        out = torch.cat([forward(net, b) for b in torch.from_numpy(x).split(256)])
    return out.numpy().astype(float) * params["ysd"] + params["ymean"]
