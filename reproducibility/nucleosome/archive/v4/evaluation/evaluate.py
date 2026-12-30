"""Locked development evaluation. Usage: python3 evaluate.py path/to/score.py"""
import argparse
import csv
import hashlib
import json
import math
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from itertools import combinations
from pathlib import Path

DEV_SHA256 = "3d67bccaa472b012a4244f7f488f8b776bc91718c9bac2995d7f5faad440e8e8"
ID_SHA256 = "4744da1a6b08670f9bcea7bf60187acd0c9e1d890362afc75a0f549ef0a7dedf"
DATA = Path(__file__).resolve().with_name("dev.tsv")
TABLE = str.maketrans("ACGT", "TGCA")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def rc(s):
    return s.translate(TABLE)[::-1]


def load_dev():
    raw = DATA.read_bytes()
    if sha(raw) != DEV_SHA256:
        raise ValueError("dev.tsv SHA-256 mismatch")
    lines = raw.decode("ascii").splitlines()
    if lines[0] != "id\tsequence\tlog_ratio_counts":
        raise ValueError("bad dev header")
    ids, sequences, labels = zip(*csv.reader(lines[1:], delimiter="\t"), strict=True)
    y = list(map(float, labels))
    if (len(y) != 1849 or len(set(sequences)) != len(y) or len(set(ids)) != len(y)
            or not all(math.isfinite(v) for v in y)
            or not all(len(s) == 150 and set(s) <= set("ACGT") and s <= rc(s)
                       for s in sequences)
            or sha(("".join(i + "\n" for i in ids)).encode("ascii")) != ID_SHA256):
        raise ValueError("unexpected dev cohort")
    return ids, sequences, y


def ranks(values):
    """Average 1-based ranks, preserving exact ties."""
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [None] * len(order)
    start = 0
    while start < len(order):
        stop = start + 1
        while stop < len(order) and values[order[start]] == values[order[stop]]:
            stop += 1
        for i in order[start:stop]:
            result[i] = (start + 1 + stop) / 2
        start = stop
    return result


def matched(sequences, y, pred, strict):
    bins = defaultdict(list)
    for i, s in enumerate(sequences):
        counts = tuple(s.count(b) for b in "ACGT")
        key = min(counts, counts[::-1]) if strict else counts[1] + counts[2]
        bins[key].append(i)
    good = correct = label_ties = score_ties = 0
    touched = set()
    for rows in bins.values():
        for i, j in combinations(rows, 2):
            if y[i] == y[j]:
                label_ties += 1
                continue
            touched.update((i, j))
            good += 1
            if pred[i] == pred[j]:
                score_ties += 1
            elif (pred[i] < pred[j]) == (y[i] < y[j]):
                correct += 1
    return dict(pairs=good, sequences=len(touched), outcome_ties=label_ties,
                score_ties=score_ties,
                concordance=(correct + score_ties / 2) / good if good else None)


def metrics(sequences, y, pred):
    if len(sequences) != len(pred) or len(y) != len(pred) or len(y) < 2:
        raise ValueError("incomplete predictions")
    for vector in (y, pred):
        if not all(math.isfinite(x) for x in vector) or min(vector) == max(vector):
            raise ValueError("nonfinite or constant vector")
    result = dict(n=len(y), spearman=statistics.correlation(ranks(y), ranks(pred)),
                  pearson=statistics.correlation(y, pred),
                  rmse_raw=math.sqrt(math.fsum((p - t) ** 2
                                               for p, t in zip(pred, y)) / len(y)),
                  same_gc=matched(sequences, y, pred, False),
                  same_acgt_rc=matched(sequences, y, pred, True))
    if not all(math.isfinite(result[k]) for k in ("spearman", "pearson", "rmse_raw")):
        raise ValueError("undefined metric")
    return result


# This separates the scoring interface from IDs and labels. It is not an OS sandbox.
WORKER = """
import json, math, sys
from pathlib import Path
namespace = {"__name__": "rule", "__file__": "score.py"}
exec(compile(Path("score.py").read_bytes(), "score.py", "exec"), namespace)
score = namespace["score"]
seqs = json.load(sys.stdin)
def call(s):
    v = score(s)
    if type(v) not in (float, int) or not math.isfinite(v):
        raise ValueError("score must return a finite real scalar")
    return float(v)
p = [call(s) for s in seqs]
table = str.maketrans("ACGT", "TGCA")
for i in reversed(range(len(seqs))):
    s = seqs[i]
    if call(s) != p[i] or call(s.translate(table)[::-1]) != p[i]:
        raise ValueError("order/repeat or reverse-complement disagreement")
print(json.dumps(p, allow_nan=False))
"""


def predict(source, seqs):
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "score.py").write_bytes(source)
        run = subprocess.run([sys.executable, "-I", "-S", "-B", "-c", WORKER],
                             cwd=tmp, text=True, input=json.dumps(seqs),
                             stdout=subprocess.PIPE, check=True)
    pred = json.loads(run.stdout)
    if not isinstance(pred, list) or len(pred) != len(seqs):
        raise ValueError("bad worker output")
    return pred


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rule", type=Path, nargs="?")
    parser.add_argument("--check", action="store_true", help="verify dev only")
    parser.add_argument("--residuals", type=Path, help="new private TSV, never publish")
    args = parser.parse_args()
    if args.check == bool(args.rule) or (args.check and args.residuals):
        parser.error("pass only --check, or a rule file with optional --residuals")
    ids, seqs, y = load_dev()
    report = dict(dev_sha256=DEV_SHA256, ids_sha256=ID_SHA256, n=len(y),
                  evaluator_sha256=sha(Path(__file__).read_bytes()),
                  python=sys.version.split()[0])
    if not args.check:
        source = args.rule.read_bytes()
        pred = predict(source, seqs)
        report.update(metrics(seqs, y, pred))
        report.update(rule_sha256=sha(source), symmetry_and_repeat=True,
                      prediction_sha256=sha("".join(
                          f"{i}\t{p.hex()}\n" for i, p in zip(ids, pred)).encode("ascii")))
        if args.residuals:
            with args.residuals.open("x", encoding="ascii", newline="") as f:
                print("id\tobserved\tpredicted\tpred_minus_obs\trank_pred_minus_obs", file=f)
                for i, t, p, tr, pr in zip(ids, y, pred, ranks(y), ranks(pred), strict=True):
                    print(i, t, p, p - t, pr - tr, sep="\t", file=f)
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
