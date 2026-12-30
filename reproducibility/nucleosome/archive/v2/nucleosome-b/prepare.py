"""Isolated GEO importer. No user-selectable partitions or raw data outputs."""

import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from itertools import takewhile
from pathlib import Path
from random import Random
from statistics import mean
import subprocess
import tempfile

from rapidfuzz.distance import Levenshtein

SALT = 13622
D = Path(".local")
ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/"
SUP = "samples/GSM355nnn/GSM355007/suppl/GSM355007_"
SOURCES = (
    (
        "series/GSE13nnn/GSE13622/soft/GSE13622_family.soft.gz",
        "1a1f7b76a505fa7a1c5c4df37332f97d998baefbeac64915eead3f544dc98780",
    ),
    (
        SUP + "SyntheticOligonucleotides_Sequencing.tab.gz",
        "022d82f4998b573bc09cb32a3ff23f2ae7b3288bc928a60f7fcfaabdec3bc850",
    ),
    (
        SUP + "sequence_annotations.txt.gz",
        "bee04f94321a42320c62feae646e230025ff15d040a43419d19aa944acead203",
    ),
)
COMP = str.maketrans("ACGT", "TGCA")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch(tmp):
    for i, (url, expected) in enumerate(SOURCES):
        dest = tmp / str(i)
        subprocess.run(
            [
                "curl",
                "--fail",
                "--silent",
                "--show-error",
                "--location",
                "--max-time",
                "120",
                "--retry",
                "3",
                "-o",
                str(dest),
                ROOT + url,
            ],
            check=True,
        )
        if digest(dest) != expected:
            raise ValueError("GEO digest mismatch")
        print("Verified GEO input", i, flush=True)


def table(tmp, idx, cols, allowed=None, platform=False):
    """Project metadata fields. For readout fields, gate by ID first."""
    with gzip.open(tmp / str(idx), "rt") as h:
        if idx == 0:
            tag, acc = ("PLATFORM", "GPL7641") if platform else ("SAMPLE", "GSM355007")
            next(line for line in h if line.strip() == f"^{tag} = {acc}")
            next(line for line in h if line.strip() == f"!{tag.lower()}_table_begin")
            lines = takewhile(lambda s: not s.startswith("!"), h)
        else:
            lines = (s for s in h if not s.startswith("#"))
        rows = csv.reader(lines, delimiter="\t")
        hdr = next(rows)
        positions = [hdr.index(k) for k in cols.split()]
        for row in rows:
            if allowed is None or row[positions[0]] in allowed:
                yield tuple(row[j] for j in positions)


def rc(seq):
    return seq.translate(COMP)[::-1]


def key(seq):
    return min(seq, rc(seq))


def metadata(tmp):
    ann = {uid: (name, s) for uid, name, s in table(tmp, 2, "ID ProbeName SEQUENCE")}
    keys = [u for (u,) in table(tmp, 0, "SEQUENCE")]
    assert set(keys) == ann.keys() and len(keys) == len(ann) == 26620
    spots = defaultdict(list)
    for uid, *fields in table(
        tmp,
        0,
        "ProbeUID ControlType ProbeName Source Organism SEQUENCE Description Chromosome Start ORF",
        platform=True,
    ):
        spots[uid].append(fields)
    byseq = defaultdict(list)
    counts = Counter()
    seen = set()
    for u, n, s in table(tmp, 1, "ProbeUID ProbeName Sequence"):
        assert u not in seen and ann[u] == (n.replace('"', ""), s) and len(s) == 150
        seen.add(u)
        ((control, probe, source, organism, short, desc, chrom, start, orf),) = spots[u]
        assert control == "0" and probe[:3] == n[:3]
        if source != "Yeast" or not n.startswith("ES_"):
            continue
        assert organism == "Saccharomyces cervisiae" and s[69:129] == short
        assert set(s) <= set("ACGT") and n == "ES_" + desc.replace(" ", "_")
        counts[int(chrom)] += 1
        byseq[key(s)].append((int(chrom), int(start), orf, u))
    assert seen == ann.keys() and counts.total() == 14261
    # Repeat the seeded metadata-only allocation exactly.
    rng = Random(SALT)
    for _ in range(10000):
        ch = list(range(1, 17))
        rng.shuffle(ch)

        def frac(v):
            return sum(map(counts.get, v)) / counts.total()

        if abs(frac(ch[:4]) - 0.20) < 0.015 and abs(frac(ch[4:7]) - 0.15) < 0.01:
            return byseq, {c: "dev" if c in ch[4:7] else "train" for c in ch[4:]}
    raise RuntimeError("Unable to reproduce allocation")


class Components:
    def __init__(self, n):
        self.p = list(range(n))

    def root(self, i):
        while i != self.p[i]:
            self.p[i] = self.p[self.p[i]]
            i = self.p[i]
        return i

    def merge(self, a, b):
        x, y = sorted((self.root(a), self.root(b)))
        self.p[y] = x


def homologs(words):
    comp = Components(len(words))
    owner = {}
    for i, s in enumerate(words):
        for k in range(111):
            j = owner.setdefault(key(s[k : k + 40]), i)
            if i != j:
                comp.merge(i, j)
    del owner
    index = defaultdict(list)
    for i, s in enumerate(words):
        strands = (s, rc(s))
        # A pair within 15 edits shares at least one intact piece of
        # a partition of the earlier sequence into 16 disjoint 9-mers.
        possible = set()
        for z in strands:
            for k in range(142):
                possible.update(index.get(z[k : k + 9], ()))
        for j in possible:
            if any(
                Levenshtein.distance(z, words[j], score_cutoff=15) < 16 for z in strands
            ):
                comp.merge(i, j)
        for k in range(0, 144, 9):
            index[s[k : k + 9]].append(i)
    return comp


def partition(tmp):
    b, role = metadata(tmp)
    words = sorted(b)
    links = homologs(words)
    locations = defaultdict(set)
    for i, s in enumerate(words):
        locations[links.root(i)].update(row[0] for row in b[s])
    groups = Components(len(words))
    entries = {"train": [], "dev": []}
    owners = {}
    coordinates = defaultdict(list)
    for i, s in enumerate(words):
        k = links.root(i)
        c = b[s][0][0]
        if len(locations[k]) != 1 or c not in role:
            continue
        groups.merge(i, k)
        for ch, pos, gene, _ in b[s]:
            coordinates[ch].append((pos, i))
            groups.merge(i, owners.setdefault((ch, (pos - 1) // 10000), i))
            if gene:
                groups.merge(i, owners.setdefault(gene, i))
        entries[role[c]].append((s, c, i, sorted(r[-1] for r in b[s])))
    for v in coordinates.values():
        v.sort()
        for (a, i), (z, j) in zip(v, v[1:]):
            if z - a < 150:
                groups.merge(i, j)
    return {
        role: [(s, c, groups.root(i), ids) for s, c, i, ids in part]
        for role, part in entries.items()
    }


def export(tmp):
    parts = partition(tmp)
    allowed = {uid for rows in parts.values() for _, _, _, ids in rows for uid in ids}
    vals = {u: float(v) for u, v in table(tmp, 1, "ProbeUID LogRatio_Counts", allowed)}
    check = {u: float(v) for u, v in table(tmp, 0, "SEQUENCE COUNT", allowed)}
    assert vals.keys() == allowed == check.keys()
    assert all(abs(vals[u] - check[u]) <= 0.0001 for u in allowed)
    assert all(
        set(x[j] for x in parts["train"]).isdisjoint(x[j] for x in parts["dev"])
        for j in range(3)
    )
    info = {}
    for role, rows in parts.items():
        path = D / (role + ".tsv")
        path.write_text(
            "".join(
                f"{s}\t{c}\t{g}\t{mean(map(vals.get, ids))!r}\n"
                for s, c, g, ids in rows
            )
        )
        original = "".join(f"{s}\t{c}\t{g}\t{','.join(ids)}\n" for s, c, g, ids in rows)
        info[role] = dict(
            data_sha256=digest(path),
            partition_sha256=hashlib.sha256(original.encode()).hexdigest(),
            n=len(rows),
            blocks=len({g for _, _, g, _ in rows}),
            chromosomes=dict(Counter(c for _, c, _, _ in rows)),
        )
    return json.dumps(info, sort_keys=True, indent=2) + "\n"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks must be enabled")
    D.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=D) as temp:
        fetch(Path(temp))
        report = export(Path(temp))
    path = Path("partitions.json")
    if path.exists() and path.read_text() != report:
        raise ValueError("Unexpected split or content")
    path.write_text(report)
    print(report)
