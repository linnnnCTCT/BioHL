"""Post hoc. Exact rank-covariance decomposition by GC count with no fitted predictor."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

from paired_results import B, SEED, ci, draw_blocks, pair_credit
from prepare import HERE, ROOT, require, git_file, sha, start
from release_once import verified_data
from replay_dev import encode
from freeze_predictions import LOCAL, write_new

PRIMARY = "9e508382a7744813c5f6dccd30f994b01b2cbe85"
HISTORICAL = "v2/nucleosome-evaluation/results/outcomes.json"
HISTORY_SHA = "c3e7d04638c8bdb5c7cd43ba4abfd067fa9bacf16149f8cd5784fb94075ed46d"


def unit(z):
    q = z-z.mean(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return q/np.sqrt((q*q).sum(axis=0))


def decomposition(z):
    # Columns: experimental readout, V3, V4 and integer GC count.
    r = unit(rankdata(z, method="average", axis=0))
    gc = z[:, 3].astype(int)
    size = np.bincount(gc)[gc]
    means = np.column_stack([np.bincount(gc, weights=v)[gc]/size for v in r[:, :3].T])
    inner = r[:, :3]-means
    between = means[:, 0] @ means[:, 1:3]
    within = inner[:, 0] @ inner[:, 1:3]
    total = r[:, 0] @ r[:, 1:3]
    require(np.allclose(total, between+within, atol=1e-11, rtol=0), "covariance identity")
    norm = unit(inner)
    centered = norm[:, 0] @ norm[:, 1:3]
    gc_rho = r[:, 3] @ r[:, 1:3]
    gc_y = r[:, 3] @ r[:, 0]
    result = dict(gc_vs_y=gc_y, V4_minus_gc=total[1]-gc_y)
    for name, pair in (("total", total), ("between", between), ("within", within),
                       ("within_renormalized", centered), ("prediction_vs_gc", gc_rho)):
        result.update({name+"_V3": pair[0], name+"_V4": pair[1], name+"_delta": pair[1]-pair[0]})
    return result


def posthoc():
    for name in ("primary.json", "release.json", "paired_results.py", "release_once.py"):
        require((HERE/name).read_bytes() == git_file(PRIMARY, "v4/evaluation/"+name), name)
    require((LOCAL/"primary.json").read_bytes() == (HERE/"primary.json").read_bytes(),
            "main results not locked")
    old = (ROOT/HISTORICAL).read_bytes()
    require(sha(old) == HISTORY_SHA, "history source")
    history = json.loads(old)["sequencing"]["models"]
    refs = {k: history[k]["rho"] for k in ("zero", "gc", "patch", "ml3", "F_ridge100", "A30b")}
    rows, _, p, outcome, _ = verified_data()
    seqs = [row[0] for row in rows]
    chrom, groups = [np.array([r[k] for r in rows]) for k in (1, 2)]
    gc = np.array([s.count("C")+s.count("G") for s in seqs])
    z = np.column_stack((outcome["Kaplan"], p["Kaplan"]["V3"], p["Kaplan"]["V4"], gc))
    estimates = decomposition(z)
    require(abs(estimates["gc_vs_y"]-refs["gc"]) < 1e-12, "GC ranking differs from prior")
    main = json.loads((HERE/"primary.json").read_bytes())["endpoints"]["sequencing"]
    require(abs(estimates["total_delta"]-main["rho"]["delta"]) < 1e-12, "main contrast")
    draws = [decomposition(z[ix]) for ix in draw_blocks(chrom, groups)]
    result = {k: dict(point=v, ci95=ci(np.array([d[k] for d in draws]))) for k,v in estimates.items()}
    pairs = {}
    for strict, name in ((False, "same_gc"), (True, "same_acgt_rc")):
        _, _, credit, _ = pair_credit(seqs, z[:, :3], strict)
        a, b = credit.T
        require(not np.any(credit == .5), "unexpected ties")
        pairs[name] = dict(both_correct=int(sum((a == 1) & (b == 1))),
                           V3_only_correct=int(sum(a > b)), V4_only_correct=int(sum(b > a)),
                           both_wrong=int(sum((a == 0) & (b == 0))))
    return dict(status="post hoc only, no rule modification or selection",
                primary_commit=PRIMARY, gc_strata=len(set(gc)),
                references=dict(source=HISTORICAL, sha256=HISTORY_SHA, historical_rho=refs),
                draws=B, seed=SEED, statistics=result, switched_pairs=pairs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_dir", type=Path)
    start(p.parse_args().private_dir)
    out = encode(posthoc())
    write_new(LOCAL/"exploratory.json", out)
    print(out.decode(), end="")
