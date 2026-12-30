"""Verify the aggregate publication from existing sealed arrays, without scoring or opening labels again."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr, rankdata

from exploratory import PRIMARY
from freeze_predictions import LOCAL, subsets
from prepare import HERE, git_file, require, start
from release_once import verified_data, LOCK, DIGEST
from replay_dev import PHASE1, FROZEN, git


def close(actual, expected):
    require(np.allclose(actual, expected, rtol=0, atol=1e-12), "estimate mismatch")


def rho(z):
    a, b = spearmanr(z, axis=0).statistic[0, 1:3]
    return [a, b, b-a]


def values(d):
    return [d[k] for k in ("V3", "V4", "delta")]


def check_private():
    for src, target in [("receipt.json", "dev.lock.json"), ("external.json", "transport.lock.json"),
                        ("author-verified.json", "author.lock.json")] + [
                            (LOCAL/k, k) for k in ("predictions.lock.json", "release.json",
                                                   "primary.json", "exploratory.json")]:
        require(Path(src).read_bytes() == (HERE/target).read_bytes(), target)
    require(json.loads((LOCAL/"opened.json").read_bytes()) == {"lock": LOCK, "sha256": DIGEST},
            "release marker")
    require(git("rev-parse", PRIMARY+"^") == [LOCK] and git("rev-parse", LOCK+"^") == [PHASE1],
            "commit order")
    for path in git("ls-tree", "-r", "--name-only", PRIMARY, "--", "v4/evaluation"):
        require((HERE/Path(path).name).read_bytes() == git_file(PRIMARY, path), path)
    report = json.loads((HERE/"author.lock.json").read_bytes())
    rounds = report["results"]
    require(report["freeze"] == FROZEN and report["selected_round"] ==
            max(rounds, key=lambda r: r["rho"])["round"] == 28, "winner")
    require(len(rounds) == 31 and len({r["prediction_sha256"] for r in rounds}) == 31,
            "dev predictions")
    require(sum(r["rho"] > rounds[r["parent"]]["rho"] for r in rounds[1:]) == 13,
            "parent comparisons")


def check_composition(rows, z, yeast, post):
    counts = np.array([[s.count(base) for base in "ACGT"] for s, *_ in rows])
    gc = counts[:, 1:3].sum(axis=1)
    s = post["statistics"]
    close(spearmanr(gc, z[:, 0]).statistic, s["gc_vs_y"]["point"])
    close(spearmanr(gc, z[:, 2]).statistic, s["prediction_vs_gc_V4"]["point"])
    # Independent covariance calculation using population-standardized ranks.
    ranks = rankdata(z, axis=0)
    scores = (ranks-ranks.mean(axis=0))/ranks.std(axis=0)
    means = np.empty_like(scores)
    for g in np.unique(gc):
        means[gc == g] = scores[gc == g].mean(axis=0)
    residual = scores-means
    require(len(np.unique(gc)) == post["gc_strata"], "GC strata")
    for k, vector in [("between", np.cov(means.T, ddof=0)[0, 1:]),
                      ("within", np.cov(residual.T, ddof=0)[0, 1:]),
                      ("within_renormalized", np.corrcoef(residual.T)[0, 1:])]:
        close([*vector, vector[1]-vector[0]],
              [s[k+"_"+suffix]["point"] for suffix in ("V3", "V4", "delta")])
    for suffix in ("V3", "V4", "delta"):
        close(s["total_"+suffix]["point"], yeast["rho"][suffix])
        close([s["total_"+suffix]["ci95"][k] for k in ("lo", "hi")],
              [yeast["ci95"][suffix][k] for k in ("lo", "hi")])
    groups = [np.flatnonzero(gc == g) for g in np.unique(gc)]
    i, j = np.array([pair for idx in groups for pair in combinations(idx, 2)]).T
    same = ((counts[i] == counts[j]).all(axis=1) | (counts[i] == counts[j, ::-1]).all(axis=1))
    for key in ("same_gc", "same_acgt_rc"):
        mask = same if key == "same_acgt_rc" else np.ones(len(i), bool)
        diff = z[i[mask]] - z[j[mask]]
        valid = diff[:, 0] != 0
        d = diff[valid]
        require((d[:, 1:] != 0).all(), "score ties")
        correct = (d[:, 1:] * d[:, :1]) > 0
        a, b = correct.mean(axis=0)
        rec = yeast["composition"][key]
        close([a, b, b-a], values(rec["point"]))
        require(len(d) == rec["pairs"] and len(diff)-len(d) == rec["outcome_ties"], key)
        hist = np.bincount(correct.astype(int) @ np.array([1, 2]), minlength=4)
        require(hist.tolist() == [post["switched_pairs"][key][k] for k in
                ("both_wrong", "V3_only_correct", "V4_only_correct", "both_correct")], key)


def check():
    check_private()
    rows, items, pred, obs, receipt = verified_data()
    main = json.loads((HERE/"primary.json").read_bytes())
    post = json.loads((HERE/"exploratory.json").read_bytes())
    require(not main["failed"] and not receipt["failed"] and len(obs) == 4, "readout status")
    require(main["paired_reps"] == post["draws"] == 5000 and main["seed"] == post["seed"] ==
            1362209 and main["max_prior_V3_discrepancy"] < 1e-12, "reference values")
    order = {"Kaplan": "sequencing", "Chen": "Chen", "Takasuka": "Takasuka"}
    z = {k: np.column_stack([obs[k], pred[k]["V3"], pred[k]["V4"]]) for k in obs}
    endpoints = {v: z[k] for k, v in order.items()}
    endpoints.update({k: z["Schnepf"][ix] for k, ix in subsets(items["Schnepf"]).items()})
    require(set(endpoints) == set(main["endpoints"]), "endpoint coverage")
    for k, data in endpoints.items():
        result = main["endpoints"][k]
        close(rho(data), values(result["rho"]))
        require(len(data) == result["n"], k)
        if "loo_delta_range" in result:
            delta = [rho(np.delete(data, i, axis=0))[2] for i in range(len(data))]
            close([min(delta), max(delta)], result["loo_delta_range"])
            require(not result["loo_invalid"], k)
    yeast = main["endpoints"]["sequencing"]
    for c, group in yeast["by_chrom"].items():
        close(rho(z["Kaplan"][[str(row[1]) == c for row in rows]]), values(group["rho"]))
    for j, model in enumerate(("V3", "V4"), 1):
        rec = yeast["secondary"][model]
        close(np.corrcoef(z["Kaplan"].T)[0, j], rec["pearson"])
        close(np.sqrt(np.mean((z["Kaplan"][:, j]-obs["Kaplan"])**2)), rec["rmse_raw"])
    check_composition(rows, z["Kaplan"], yeast, post)
    intervals = [e["ci95"] for e in main["endpoints"].values() if "ci95" in e]
    intervals += [yeast["chromosome_ci95"]] + [e["ci95"] for e in yeast["composition"].values()]
    intervals.append({name: rec["ci95"] for name, rec in post["statistics"].items()})
    require(all(c["invalid"] == 0 and c["lo"] <= c["hi"]
                for group in intervals for c in group.values()), "interval integrity")
    print("Verified 7 receipts, 6 endpoints, 4 chromosome estimates, 2 pair sets and the GC decomposition.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_dir", type=Path)
    start(p.parse_args().private_dir)
    check()
