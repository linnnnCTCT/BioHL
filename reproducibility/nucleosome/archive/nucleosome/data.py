"""Public GEO input audit, chromosome split, and local label separation."""

import csv
import gzip
import hashlib
import json
import random
import statistics
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

from rapidfuzz.distance import Levenshtein

ROOT = Path("local")
RAW = ROOT / "raw"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/"
SAMPLE = "samples/GSM355nnn/GSM355007/suppl/GSM355007_"
FILES = {
    "family.gz": (
        "series/GSE13nnn/GSE13622/soft/GSE13622_family.soft.gz",
        "1a1f7b76a505fa7a1c5c4df37332f97d998baefbeac64915eead3f544dc98780",
    ),
    "seq.gz": (
        SAMPLE + "SyntheticOligonucleotides_Sequencing.tab.gz",
        "022d82f4998b573bc09cb32a3ff23f2ae7b3288bc928a60f7fcfaabdec3bc850",
    ),
    "annot.gz": (
        SAMPLE + "sequence_annotations.txt.gz",
        "bee04f94321a42320c62feae646e230025ff15d040a43419d19aa944acead203",
    ),
}
PARTS = ("train", "dev", "test")
SEED = 13622
TABLE = str.maketrans("ACTG", "TGAC")


def rc(s):
    return s.translate(TABLE)[::-1]


def canonical(s):
    return min(s, rc(s))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    Path(path).write_text(
        json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


def check(ok, msg="unexpected GEO format"):
    if not ok:
        raise ValueError(msg)


def fetch():
    RAW.mkdir(exist_ok=True, parents=True)
    for name, (loc, digest) in FILES.items():
        path = RAW / name
        if not path.exists():
            time.sleep(0.4)
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "3",
                    "--max-time",
                    "120",
                    BASE + loc,
                    "-o",
                    str(path) + ".partial",
                ],
                check=True,
            )
            Path(str(path) + ".partial").replace(path)
        check(sha(path) == digest, "source checksum changed: " + name)


def soft(accession):
    with gzip.open(RAW / "family.gz", "rt") as f:
        kind = "platform" if accession.startswith("GPL") else "sample"
        for line in f:
            if line.strip() == f"^{kind.upper()} = {accession}":
                break
        for line in f:
            if line.strip() == f"!{kind}_table_begin":
                break
        yield from csv.DictReader(
            iter(lambda: next(f).rstrip("\n"), f"!{kind}_table_end"), delimiter="\t"
        )


def supplement(name):
    with gzip.open(RAW / name, "rt") as f:
        yield from csv.DictReader(
            (s for s in f if not s.startswith("#")), delimiter="\t"
        )


def metadata():
    spots = list(soft("GPL7641"))
    counts = Counter(i["ProbeUID"] for i in spots)
    platform = {i["ProbeUID"]: i for i in spots}
    ann = {r["ID"]: (r["ProbeName"], r["SEQUENCE"]) for r in supplement("annot.gz")}
    keys = [r["SEQUENCE"] for r in soft("GSM355007")]  # numeric IDs, despite header
    check(len(ann) == len(keys) == len(set(keys)) == 26620 and set(ann) == set(keys))
    rows, seen, sources = [], set(), Counter()
    for row in supplement("seq.gz"):
        uid, name, seq = row["ProbeUID"], row["ProbeName"], row["Sequence"]
        check(uid not in seen and ann[uid] == (name.replace('"', ""), seq))
        seen.add(uid)
        m = platform[uid]
        check(counts[uid] == 1 and m["ControlType"] == "0")
        check(name[:3] == m["ProbeName"][:3] and len(seq) == 150)
        sources[(name[:2] + "/" + (m["Source"] or "unassigned"))] += 1
        if m["Source"] != "Yeast":
            continue
        check(m["Organism"] == "Saccharomyces cervisiae")  # spelling in GPL7641
        check(seq[69:129] == m["SEQUENCE"] and set(seq) <= set("ACGT"))
        if not name.startswith("ES_"):
            continue
        check(name == "ES_" + m["Description"].replace(" ", "_"))
        rows.append(
            dict(
                uid=uid,
                seq=seq,
                chrom=int(m["Chromosome"]),
                start=int(m["Start"]),
                orf=m["ORF"],
            )
        )
    check(seen == set(ann) and len(rows) == 14261)
    return rows, dict(
        platform_spots=len(spots),
        one_to_one=len(seen),
        assay_source_counts=dict(sources),
        es_rows=len(rows),
        es_forward_unique=len(set(x["seq"] for x in rows)),
        es_canonical_unique=len(set(canonical(x["seq"]) for x in rows)),
    )


def assignment(rows):
    counts = Counter(i["chrom"] for i in rows)
    rng = random.Random(SEED)
    check(sorted(counts) == list(range(1, 17)))
    for trial in range(1, 10001):
        c = list(range(1, 17))
        rng.shuffle(c)
        test, dev = (sum(counts[i] for i in g) / len(rows) for g in (c[:4], c[4:7]))
        if abs(test - 0.20) < 0.015 and abs(dev - 0.15) < 0.01:
            return dict(zip(c, ["test"] * 4 + ["dev"] * 3 + ["train"] * 9)), trial
    raise ValueError("no split")


class Union:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def link(self, i, j):
        i, j = self.find(i), self.find(j)
        self.parent[max(i, j)] = min(i, j)


def connect(seqs):
    """Exact for the specified cutoffs, including indels and opposite strands."""
    union = Union(len(seqs))
    owner = {}
    long_hits = set()
    for i, s in enumerate(seqs):
        for k in range(len(s) - 39):
            word = canonical(s[k : k + 40])
            j = owner.setdefault(word, i)
            if i != j:
                long_hits.add((j, i))
                union.link(i, j)
    del owner
    index = defaultdict(list)
    examined = near = extra = 0
    for i, s in enumerate(seqs):
        # 16 disjoint 9-mers in each earlier string. <=15 edits leave at
        # least one intact. Scan all offsets of both strands for that word.
        hits = set()
        r = rc(s)
        for orient in (s, r):
            for k in range(142):
                hits.update(index.get(orient[k : k + 9], ()))
        for j in hits:
            examined += 1
            if any(
                Levenshtein.distance(seqs[j], t, score_cutoff=15) <= 15 for t in (s, r)
            ):
                near += 1
                extra += union.find(i) != union.find(j)
                union.link(i, j)
        for word in set(s[k : k + 9] for k in range(0, 144, 9)):
            index[word].append(i)
    return union, dict(
        shared40_owner_links=len(long_hits),
        edit_candidates=examined,
        edit_pairs=near,
        edit_additional_unions=extra,
    )


def split(rows, audit):
    mapping, audit["draw"] = assignment(rows)
    audit["chromosomes"] = mapping
    byseq = defaultdict(list)
    orfs = defaultdict(set)
    for row in rows:
        byseq[canonical(row["seq"])].append(row)
        if row["orf"]:
            orfs[row["orf"]].add(row["chrom"])
    check(all(len(chrs) == 1 for chrs in orfs.values()), "ORF crosses chromosomes")
    seqs = sorted(byseq)
    links, stats = connect(seqs)
    audit.update(stats)
    chroms = defaultdict(set)
    for i, s in enumerate(seqs):
        chroms[links.find(i)].update(row["chrom"] for row in byseq[s])
    bad = {k for k, v in chroms.items() if len(v) > 1}
    keep = [i for i in range(len(seqs)) if links.find(i) not in bad]
    audit.update(cross_chr_components_removed=len(bad), removed=len(seqs) - len(keep))
    groups = Union(len(seqs))
    index = {}
    starts = defaultdict(list)
    for i in keep:
        groups.link(i, links.find(i))
        for row in byseq[seqs[i]]:
            chrom, start, gene = row["chrom"], row["start"], row["orf"]
            starts[chrom].append((start, i))
            groups.link(i, index.setdefault((chrom, (start - 1) // 10000), i))
            if gene:
                groups.link(i, index.setdefault(gene, i))
    for positions in starts.values():
        positions.sort()
        for (left, i), (right, j) in zip(positions, positions[1:]):
            if right - left < 150:
                groups.link(i, j)
    parts = {p: [] for p in PARTS}
    for i in keep:
        s = seqs[i]
        c = byseq[s][0]["chrom"]
        uids = ",".join(sorted(r["uid"] for r in byseq[s]))
        parts[mapping[c]].append((s, c, groups.find(i), uids))
    audit["partitions"] = {}
    for part, values in parts.items():
        path = ROOT / (part + ".tsv")
        path.write_text("".join(f"{s}\t{c}\t{g}\t{ids}\n" for s, c, g, ids in values))
        size = Counter(v[2] for v in values)
        audit["partitions"][part] = dict(
            n=len(values),
            blocks=len(size),
            largest_block=max(size.values()),
            sha256=sha(path),
            n_by_chrom=dict(Counter(v[1] for v in values)),
            original_rows=sum(1 + v[3].count(",") for v in values),
        )
    for a in PARTS:
        for b in PARTS:
            if a < b:
                for j in range(3):
                    check(not ({v[j] for v in parts[a]} & {v[j] for v in parts[b]}))
    return parts


def load(part):
    check(part in PARTS)
    path = ROOT / (part + ".tsv")
    config = json.loads((ROOT / "audit.json").read_text())
    check(sha(path) == config["partitions"][part]["sha256"], "partition hash mismatch")
    return [
        (s, int(c), int(g), ids)
        for s, c, g, ids in csv.reader(path.read_text().splitlines(), delimiter="\t")
    ]


def outcomes(rows):
    """Open numerical fields for the specified IDs only. Test called inside locked release."""
    wanted = {u for _, _, _, ids in rows for u in ids.split(",")}
    y = {
        r["ProbeUID"]: float(r["LogRatio_Counts"])
        for r in supplement("seq.gz")
        if r["ProbeUID"] in wanted
    }
    ref = {
        r["SEQUENCE"]: float(r["COUNT"])
        for r in soft("GSM355007")
        if r["SEQUENCE"] in wanted
    }
    check(wanted == y.keys() == ref.keys())
    dif = max(abs(y[i] - ref[i]) for i in wanted)
    check(dif <= 0.0001, f"large SOFT discrepancy {dif}")
    vals = [[y[i] for i in ids.split(",")] for _, _, _, ids in rows]
    return [statistics.mean(v) for v in vals], dict(
        measured=len(y),
        soft_abs_max=dif,
        collapsed_groups=sum(len(v) > 1 for v in vals),
        collapsed_discordant=sum(len(set(v)) > 1 for v in vals),
    )


if __name__ == "__main__":
    fetch()
    rows, audit = metadata()
    split(rows, audit)
    locked = Path("results/split.json")
    dump(ROOT / "audit.json", audit)
    if locked.exists():
        check(sha(locked) == sha(ROOT / "audit.json"), "split differs from original")
    for part in ("train", "dev"):
        values, stats = outcomes(load(part))
        dump(ROOT / (part + ".json"), dict(y=values, pairing=stats))
        print(part, stats)
    print(json.dumps(audit, indent=2))
