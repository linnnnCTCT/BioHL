"""Independent cross-partition diagnostic over label-free manifests."""

from collections import defaultdict
from pathlib import Path
from itertools import combinations
from rapidfuzz.distance.Levenshtein import distance
import json


def rev(s):
    return "".join(dict(A="T", T="A", C="G", G="C")[b] for b in reversed(s))


def scan(part):
    records = []
    for line in Path("local/" + part + ".tsv").read_text().splitlines():
        seq, c, b, ids = line.split("\t")
        if len(seq) != 150 or rev(seq) < seq:
            raise RuntimeError("invalid canonical key")
        records.append((seq, c, b, ids))
    if len({i[0] for i in records}) != len(records):
        raise RuntimeError("within-set duplicates")
    return records


def audit():
    stats = {}
    for a, b in combinations(("train", "dev", "test"), 2):
        left, right = scan(a), scan(b)
        for pos in range(3):
            if {i[pos] for i in left} & {i[pos] for i in right}:
                raise RuntimeError("cross-set identity, chromosome or block")
        index, exact = defaultdict(list), set()
        for seq, *_ in left:
            # Offset 6 instead of offset 0; index both strands of the left side.
            for t in (seq, rev(seq)):
                for start in range(6, 150, 9):
                    index[t[start : start + 9]].append(t)
                exact.update(t[i : i + 40] for i in range(111))
        compared = 0
        for seq, *_ in right:
            if any(seq[i : i + 40] in exact for i in range(111)):
                raise RuntimeError("shared 40-mer")
            candidates = {s for i in range(142) for s in index.get(seq[i : i + 9], ())}
            compared += len(candidates)
            if any(distance(t, seq, score_cutoff=15) <= 15 for t in candidates):
                raise RuntimeError("near duplicate")
        stats[a + "-" + b] = dict(
            exact_or_rc=0,
            shared40=0,
            edit_le_15=0,
            block_overlap=0,
            chromosome_overlap=0,
            total_pairs=len(left) * len(right),
            oriented_candidates=compared,
        )
    return stats


if __name__ == "__main__":
    res = audit()
    print(res)
    Path("local/leakage.json").write_text(
        json.dumps(res, indent=2, sort_keys=True) + "\n"
    )
