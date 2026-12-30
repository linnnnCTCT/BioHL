#!/usr/bin/env python3
"""Verify row-level binary assay predictions (independent, new scorer).

Both files must use the same stable public row IDs, one record per ID.
Labels are supplied by the local assay data reconstruction, not this repo.
Scores are interpreted as higher -> more likely positive.
"""
import argparse, csv, json, math
from collections import defaultdict
from fractions import Fraction

def read_keyed(path, column, parser, group_column=None):
    rows = {}
    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        need = {"row_id", column}
        if group_column:
            need.add(group_column)
        if not need <= set(reader.fieldnames or []):
            raise ValueError(f"{path}: missing required columns {need}")
        for row in reader:
            key = row["row_id"]
            if not key or key in rows:
                raise ValueError(f"{path}: empty/duplicate row ID")
            value = parser(row[column])
            if group_column:
                value = (value, row[group_column])
                if not value[1]:
                    raise ValueError(f"{path}: empty group")
            rows[key] = value
    if not rows:
        raise ValueError(f"{path}: no records")
    return rows

def label(v):
    if v not in ("0", "1"):
        raise ValueError("Label must be integer 0 or 1")
    return int(v)

def score(v):
    f = float(v)
    if not math.isfinite(f):
        raise ValueError("Score must be finite")
    return f

def precision_recall(data):
    """Return AP and trapezoid AUPRC; no-positive set is undefined.

    At each unique threshold, count all equal scores in one block.
    Precision at zero recall is 1 (the empty selected set).
    """
    n = len(data)
    p = sum(y for y, s in data)
    if p == 0:
        return {"n": n, "positive": p, "ap": None, "trapezoid": None}
    blocks = defaultdict(list)
    for y, s in data:
        blocks[s].append(y)
    ap = Fraction(0)
    trap = Fraction(0)
    count = hits = 0
    prev_prec = Fraction(1)
    for s in sorted(blocks, reverse=True):
        block = blocks[s]
        gained = sum(block)
        hits += gained
        count += len(block)
        prec = Fraction(hits, count)
        recall_delta = Fraction(gained, p)
        ap += recall_delta * prec
        trap += recall_delta * (prec + prev_prec) / 2
        prev_prec = prec
    return {"n": n, "positive": p, "ap": float(ap), "trapezoid": float(trap)}

def summarize(labels, pred, grouped=False):
    if labels.keys() != pred.keys():
        raise ValueError(f"Coverage mismatch: missing {len(labels.keys()-pred.keys())}, unexpected {len(pred.keys()-labels.keys())}")
    data = [(labels[k][0] if grouped else labels[k], pred[k]) for k in labels]
    out = {"pooled": precision_recall(data)}
    if grouped:
        groups = defaultdict(list)
        for k, (y, group) in labels.items():
            groups[group].append((y, pred[k]))
        out["groups"] = {k: precision_recall(v) for k,v in sorted(groups.items())}
        valid = [x for x in out["groups"].values() if x["positive"]]
        out["defined_groups"] = len(valid)
        for m in ("ap","trapezoid"):
            out["macro_"+m] = sum(v[m] for v in valid)/len(valid) if valid else None
            out["weighted_"+m] = sum(v[m]*v["n"] for v in valid)/sum(v["n"] for v in valid) if valid else None
    return out

def self_test():
    assert precision_recall([(1,.9),(0,.1)])["ap"] == 1
    assert precision_recall([(0,.9),(1,.1)])["ap"] == .5
    assert precision_recall([(1,.5),(0,.5)])["ap"] == .5
    assert precision_recall([(1,.5),(0,.5)])["trapezoid"] == .75
    assert precision_recall([(0,.5)])["ap"] is None
    out = summarize({"a":(1,"I"),"b":(0,"II")},{"a":.7,"b":.6},True)
    assert out["defined_groups"]==1 and out["macro_ap"]==1
    try:
        summarize({"a":1},{"b":.5})
    except ValueError:
        pass
    else:
        raise AssertionError("ID coverage mismatch accepted")
    print("self-test OK: AP, ties, trapezoid, no positives, coverage and group weighting")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--labels", help="CSV row_id,label[,chromosome]")
    p.add_argument("--predictions", help="CSV row_id,score")
    p.add_argument("--group-column", default=None)
    p.add_argument("--self-test", action="store_true")
    a=p.parse_args()
    if a.self_test:
        self_test()
        return
    if not a.labels or not a.predictions:
        p.error("--labels and --predictions are required")
    labels=read_keyed(a.labels,"label",label,a.group_column)
    pred=read_keyed(a.predictions,"score",score)
    print(json.dumps(summarize(labels,pred,a.group_column is not None),indent=2,allow_nan=False))

if __name__=="__main__":
    main()
