"""V33 A. Rank recorded observations using the included frozen parameters."""
import sys
sys.dont_write_bytecode = True

import argparse
import csv
import gzip
import json
import math
import os
from pathlib import Path

import features
import group
import a11_score
import prior



def load_parameters():
    root=Path(__file__).resolve().parent
    base=json.loads(gzip.decompress((root/"A11.json.gz").read_bytes()))
    layer=json.loads(gzip.decompress((root/"model.json.gz").read_bytes()))
    if base["version"]!="A11" or layer["version"] not in ("A28","A29","A30"):
        raise ValueError("unexpected parameter versions")
    if layer["shared"]["version"]!="A21":
        raise ValueError("expected the A21 non-direct control")
    expected={"A28":"shared","A29":"shared","A30":"A30"}[layer["version"]]
    if expected=="shared":
        if layer["direct"]!="shared":
            raise ValueError("expected the common A21 regressor")
        fits=[layer["shared"]]
    else:
        if layer["direct"]["version"]!=expected:
            raise ValueError("unexpected direct parameters")
        fits=[layer["shared"],layer["direct"]]
    if any(len(x["trees"])!=256 or len(x["names"])!=46 for x in fits):
        raise ValueError("unexpected dimensions")
    return base,layer


def adjust(row,score,layer):
    if not features.direct(row):
        return group.apply(row,score,layer["shared"])
    fitted=layer["shared"] if layer["direct"]=="shared" else layer["direct"]
    wt,_,_,left,right=row
    ratio=a11_score.forest_mean(group.profile(wt,left,right),fitted)
    r=max(.25,min(4.,ratio))
    c=r if layer["version"]=="A28" else math.sqrt(r)
    if layer["version"]=="A29":
        if score==0. or score==1. or c==1.:
            return score
        return -math.expm1(c*math.log1p(-score))
    return c*score/(1.+(c-1.)*score)


def score(row,model):
    base,layer=model
    return adjust(row,a11_score.score(row,base),layer)


def predict(input_path, output_path):
    if os.path.exists(output_path) and os.path.samefile(input_path, output_path):
        raise ValueError("choose a different output file")
    model = load_parameters()
    with open(input_path, encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        header = rows.fieldnames or ()
        if len(header) != len(prior.FIELDS) or set(header) != set(prior.FIELDS):
            raise ValueError("expected six fields including row_id and the observed pair")
        with open(output_path, "w", encoding="utf-8", newline="") as result:
            writer = csv.writer(result, delimiter="\t", lineterminator="\n")
            writer.writerow(("row_id", "score"))
            for r in rows:
                if None in r or None in r.values() or not r["row_id"]:
                    raise ValueError("invalid observation")
                row = features.checked(r["wt"], r["obs"], int(r["pos"]),
                                       int(r["left"]), int(r["right"]))
                value = score(row, model)
                if not math.isfinite(value):
                    raise ArithmeticError("non-finite output")
                writer.writerow((r["row_id"], format(value, ".17g")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    predict(args.input, args.output)
