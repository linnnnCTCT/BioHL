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
from struct import Struct

import features
import second
import contextual
import prior

FLOAT = Struct("<f")


def load_parameters():
    data = Path(__file__).resolve().with_name("model.json.gz")
    model = json.loads(gzip.decompress(data.read_bytes()))
    if model["version"] not in ("A10", "A11", "A12") or len(model["trees"]) != 384 or len(model["specialist"]["trees"]) != 160:
        raise ValueError("unexpected frozen parameters")
    return model


def score(row, model):
    """No row identifier or batch information is available here."""
    x = features.baseline(row)
    if "sites" in model:
        x.update(features.mechanism_features(row, model["sites"]))
    if "ridge" in model:
        x.update(features.lexical_features(row, features.affected(row),
                                           model["ridge"], model["enrichment"]))
    x.update(second.competition(row, model["sites"]))
    if "long_coef" in model:
        x.update(second.long_effect(row, second.terms(row), model["long_coef"]))
    shared = forest_mean(x, model)
    if features.direct(row):
        return shared
    if model["version"] == "A11":
        x.update(contextual.context(row))
    return 0.5 * (shared + forest_mean(x, model["specialist"]))


def forest_mean(x, model):
    # Tree split thresholds are double precision, inputs are single precision.
    values = [FLOAT.unpack(FLOAT.pack(x[name]))[0] for name in model["names"]]
    leaves = []
    for tree in model["trees"]:
        node = tree[0]
        while isinstance(node, list):
            col, threshold, left, right = node
            node = tree[left if values[col] <= threshold else right]
        leaves.append(node)
    return math.fsum(leaves) / len(leaves)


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
