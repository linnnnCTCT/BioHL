"""Phase 2D. Paired estimates using locked predictions and released outcomes only."""
import argparse
from collections import defaultdict
from itertools import combinations, product
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import rankdata, spearmanr

from evaluate import metrics
from freeze_predictions import HERE, LOCAL, RULES, subsets, write_new
from prepare import ROOT, require, start
from release_once import verified_data
from replay_dev import encode
from transport import components, words

B, SEED = 5000, 1362209


def ci(x):
    a = x[np.isfinite(x)]
    lo, hi = np.quantile(a, [.025, .975]) if len(a) else (None, None)
    return dict(lo=lo, hi=hi, invalid=len(x)-len(a))


def draw_blocks(chrom, group, reps=B):
    """Same ordered strata, sorted block IDs and RNG draws as the V2 paired analysis."""
    rng = np.random.default_rng(SEED)
    buckets = []
    for c in np.unique(chrom):
        bucket = [np.flatnonzero(group == g) for g in np.unique(group[chrom == c])]
        require(all((chrom[ix] == c).all() for ix in bucket), "cross-chromosome block")
        buckets.append(bucket)
    for _ in range(reps):
        yield np.concatenate([bucket[j] for bucket in buckets
                              for j in rng.integers(len(bucket), size=len(bucket))])


def draw_chrom(chrom):
    strata = [np.flatnonzero(chrom == c) for c in np.unique(chrom)]
    for draw in product(range(len(strata)), repeat=len(strata)):
        yield np.concatenate([strata[i] for i in draw])


def schnepf_groups(sequences):
    owners = {}
    groups = list(range(len(sequences)))
    for i, s in enumerate(sequences):
        for w in words([s]):
            j = owners.setdefault(w, i)
            a, b = sorted((groups[i], groups[j]))
            if a != b:
                groups = [a if g == b else g for g in groups]
    return np.array(groups)


def rank_stats(z):
    ranks = rankdata(z, method="average", axis=0)
    centered = ranks-ranks.mean(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        scaled = centered / np.sqrt((centered**2).sum(axis=0))
    a, b = scaled[:, 0] @ scaled[:, 1:]
    return np.array([a, b, b-a])


def estimates(x):
    return {k: float(v) if math.isfinite(v) else None
            for k, v in zip(("V3", "V4", "delta"), x, strict=True)}


def intervals(matrix):
    return {k: ci(x) for k, x in zip(("V3", "V4", "delta"), matrix.T, strict=True)}


def pair_credit(sequences, z, strict):
    bins = defaultdict(list)
    for i, s in enumerate(sequences):
        counts = tuple(s.count(b) for b in "ACGT")
        k = min(counts, counts[::-1]) if strict else sum(counts[1:3])
        bins[k].append(i)
    pairs = [p for group in bins.values() for p in combinations(group, 2)]
    i, j = np.asarray(pairs, dtype=int).reshape(-1, 2).T
    valid = z[i, 0] != z[j, 0]
    i, j = i[valid], j[valid]
    sign = np.sign(z[i]-z[j])
    return i, j, (1 + sign[:, :1]*sign[:, 1:])/2, int((~valid).sum())


def weighted_concordance(i, j, credit, labels, weights):
    # Each unordered pair contributes once with multiplicity w_i*w_j, including within blocks.
    n = weights.shape[1]
    key = labels[i]*n + labels[j]

    def total(w):
        m = np.bincount(key, weights=w, minlength=n*n).reshape(n, n)
        return ((weights @ m)*weights).sum(axis=1)
    denominator = total(np.ones(len(i)))
    with np.errstate(divide="ignore", invalid="ignore"):
        a, b = [total(v)/denominator for v in credit.T]
    return np.column_stack((a, b, b-a))


def orientation(sequences, z, labels, weights, strict):
    i, j, credit, tied = pair_credit(sequences, z, strict)
    used = np.unique(np.r_[i, j])
    blocks = len(np.unique(labels[used]))
    ans = dict(pairs=len(i), sequences=len(used), blocks=blocks, outcome_ties=tied,
               score_ties={k: int(sum(col == .5)) for k, col in zip(RULES, credit.T)},
               point=None, ci95=None)
    if len(i):
        a, b = credit.mean(axis=0)
        ans["point"] = estimates([a, b, b-a])
        if len(i) >= 100 and blocks >= 20:
            ans["ci95"] = intervals(weighted_concordance(i, j, credit, labels, weights))
    return ans


def native(sequences, z, chrom, groups, *, yeast=False):
    require(len(sequences) == len(z) == len(chrom) == len(groups) and np.isfinite(z).all(),
            "paired analysis dimensions")
    units, ix, size = np.unique(groups, return_inverse=True, return_counts=True)
    rho = rank_stats(z)
    for j in range(2):
        require(abs(spearmanr(z[:, 0], z[:, j+1]).statistic-rho[j]) < 1e-12, "Spearman check")
    draws = np.empty((B, 3))
    wt = np.empty((B, len(units)))
    for i, idx in enumerate(draw_blocks(chrom, groups)):
        draws[i] = rank_stats(z[idx])
        n = np.bincount(ix[idx], minlength=len(units))
        require((n % size == 0).all(), "torn block")
        wt[i] = n // size
    result = dict(n=len(z), blocks=len(units), rho=estimates(rho), ci95=intervals(draws))
    if yeast:
        whole = np.stack([rank_stats(z[idx]) for idx in draw_chrom(chrom)])
        require(whole.shape == (256, 3), "whole chromosomes")
        result.update(chromosome_ci95=intervals(whole), enumerations=len(whole),
                      by_chrom={}, composition={}, secondary={})
        for c in np.unique(chrom):
            keep = chrom == c
            result["by_chrom"][str(c)] = dict(n=int(keep.sum()), blocks=len(np.unique(groups[keep])),
                                              rho=estimates(rank_stats(z[keep])))
        for kind in ("same_gc", "same_acgt_rc"):
            result["composition"][kind] = orientation(sequences, z, ix, wt, kind == "same_acgt_rc")
        for col, model in enumerate(RULES, 1):
            # Independent standard-library evaluator from the dev package.
            raw = metrics(sequences, z[:, 0].tolist(), z[:, col].tolist())
            require(abs(raw["spearman"] - rho[col-1]) < 1e-12, "independent Spearman")
            for k, rec in result["composition"].items():
                require(raw[k]["concordance"] == rec["point"][model]
                        and raw[k]["pairs"] == rec["pairs"], "pair diagnostic")
            result["secondary"][model] = {k: raw[k] for k in ("pearson", "rmse_raw")}
    return result


def transfer(items, z):
    rho = rank_stats(z) if len(z) >= 3 else np.full(3, np.nan)
    loo = np.array([rank_stats(np.delete(z, i, axis=0))[2] for i in range(len(z))])
    valid = loo[np.isfinite(loo)]
    return dict(n=len(z), groups=components(items), rho=estimates(rho),
                loo_delta_range=[float(min(valid)), float(max(valid))] if len(valid) else None,
                loo_invalid=len(loo)-len(valid))


def checks(results):
    previous = json.loads((ROOT/"v3/evaluation/results/estimates.json").read_bytes())
    differences = []
    for name in ("sequencing", "natural29", "all37", "without601"):
        if name not in results:
            continue
        new, old = results[name], previous[name]
        require(new["blocks"] == old["blocks"] and new["n"] == old["n"], "legacy samples")
        rule = old["models"]["rule"]
        differences.append(abs(new["rho"]["V3"]-rule["rho"]))
        for bound in ("lo", "hi", "invalid"):
            differences.append(abs(new["ci95"]["V3"][bound]-rule["rho_ci"][bound]))
            if name == "sequencing":
                differences.append(abs(new["chromosome_ci95"]["V3"][bound]-rule["chrom_rho_ci"][bound]))
                for cur, prior in (("same_gc", "GC"), ("same_acgt_rc", "bases")):
                    entry, ref = new["composition"][cur], old["composition"][prior]
                    differences.append(abs(entry["point"]["V3"]-ref["concordance"]))
                    differences.append(abs(entry["ci95"]["V3"][bound]-ref["ci"][bound]))
    return max(differences, default=None)


def primary():
    rows, items, predictions, y, receipt = verified_data()
    require(encode(receipt) == (HERE/"release.json").read_bytes(), "release identity")
    results = {}
    for name in y:
        z = np.column_stack([y[name]] + [predictions[name][k] for k in RULES])
        if name == "Kaplan":
            chrom, group = [np.array([row[i] for row in rows]) for i in (1, 2)]
            results["sequencing"] = native([r[0] for r in rows], z, chrom, group, yeast=True)
        elif name == "Schnepf":
            all_seqs = [s for (s,) in items[name].values()]
            for key, idx in subsets(items[name]).items():
                seqs = [all_seqs[i] for i in idx]
                results[key] = native(seqs, z[idx], np.zeros(len(idx)), schnepf_groups(seqs))
        else:
            results[name] = transfer(items[name], z)
    return dict(endpoints=results, failed=receipt["failed"], paired_reps=B, seed=SEED,
                contrast="V4 minus V3", max_prior_V3_discrepancy=checks(results))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_dir", type=Path)
    start(p.parse_args().private_dir)
    results = primary()
    write_new(LOCAL/"primary.json", encode(results))
    print(encode(results).decode(), end="")
