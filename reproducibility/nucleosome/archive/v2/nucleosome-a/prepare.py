"""A single-use gate for the original split. No public interface for other partitions."""

import collections as co
import csv, gzip, hashlib, io, json, random, statistics, subprocess
from pathlib import Path
from rapidfuzz.distance import Levenshtein
from operator import itemgetter

ROOT = Path("local")
HOST = "https://ftp.ncbi.nlm.nih.gov/geo/"
PREFIX = "samples/GSM355nnn/GSM355007/suppl/GSM355007_"
SOURCES = {
    "soft": (
        "series/GSE13nnn/GSE13622/soft/GSE13622_family.soft.gz",
        "1a1f7b76a505fa7a1c5c4df37332f97d998baefbeac64915eead3f544dc98780",
    ),
    "probes": (
        PREFIX + "SyntheticOligonucleotides_Sequencing.tab.gz",
        "022d82f4998b573bc09cb32a3ff23f2ae7b3288bc928a60f7fcfaabdec3bc850",
    ),
    "annotations": (
        PREFIX + "sequence_annotations.txt.gz",
        "bee04f94321a42320c62feae646e230025ff15d040a43419d19aa944acead203",
    ),
}


def require(cond):
    if not cond:
        raise ValueError("GEO gate failed closed")


def digest(x):
    return hashlib.sha256(x).hexdigest()


def acquire():
    inputs = {}
    for label, (rel, want) in SOURCES.items():
        blob = subprocess.check_output(
            ["curl", "-fsSL", "--max-time", "180", "--retry", "3", HOST + rel]
        )
        require(digest(blob) == want)
        inputs[label] = blob
        print(label, "verified", flush=True)
    return inputs


def section(blob, tag=None):
    with gzip.open(io.BytesIO(blob), "rb") as stream:
        if tag:
            kind = "PLATFORM" if tag.startswith("GPL") else "SAMPLE"
            for line in stream:
                if line.strip() == f"^{kind} = {tag}".encode():
                    break
            for line in stream:
                if line.strip() == f"!{kind.lower()}_table_begin".encode():
                    break
        for line in stream:
            if tag and line.startswith(b"!"):
                return
            if not line.startswith(b"#"):
                yield line.rstrip(b"\r\n")


def table(blob, tag=None, *, columns=None, allow=None):
    lines = section(blob, tag)
    header = next(lines).decode().split("\t")
    if columns is None:
        yield from csv.DictReader(
            (b.decode() for b in lines), fieldnames=header, delimiter="\t"
        )
        return
    indices = [header.index(col) for col in columns]
    for raw in lines:
        # First field requested is the ID. Never interpret any other field
        # of an outcome record until its ID is on the explicit allowlist.
        key = raw.split(b"\t", indices[0] + 1)[indices[0]].strip(b'"').decode()
        if allow is not None and key not in allow:
            continue
        parts = raw.split(b"\t", max(indices) + 1)
        yield tuple(parts[i].strip(b'"').decode() for i in indices)


def collect(inputs):
    catalogue = co.defaultdict(list)
    for row in table(inputs["soft"], "GPL7641"):
        catalogue[row["ProbeUID"]].append(row)
    ann = {
        r["ID"]: (r["ProbeName"], r["SEQUENCE"]) for r in table(inputs["annotations"])
    }
    seen = set()
    rows = []
    for uid, name, s in table(
        inputs["probes"], columns=["ProbeUID", "ProbeName", "Sequence"]
    ):
        require(uid not in seen and ann[uid] == (name.replace('"', ""), s))
        seen.add(uid)
        (meta,) = catalogue[uid]
        require(
            meta["ControlType"] == "0"
            and name[:3] == meta["ProbeName"][:3]
            and len(s) == 150
        )
        if meta["Source"] == "Yeast" and name.startswith("ES_"):
            require(
                meta["Organism"] == "Saccharomyces cervisiae"
                and set(s) <= set("ACGT")
                and s[69:129] == meta["SEQUENCE"]
            )
            require(name == "ES_" + meta["Description"].replace(" ", "_"))
            rows.append(
                (s, int(meta["Chromosome"]), int(meta["Start"]), meta["ORF"], uid)
            )
    require(len(ann) == 26620 and seen == set(ann) and len(rows) == 14261)
    return rows


def orientation(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def canon(s):
    return min(s, orientation(s))


class Groups:
    def __init__(self, n):
        self.parent = list(range(n))

    def root(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def join(self, x, y):
        a, b = sorted((self.root(x), self.root(y)))
        self.parent[b] = a


def split_keys(rows):
    n = co.Counter(r[1] for r in rows)
    require(sorted(n) == list(range(1, 17)))
    gen = random.Random(13622)
    for _ in range(10000):
        order = sorted(n)
        gen.shuffle(order)
        if (
            abs(sum(n[c] for c in order[:4]) / len(rows) - 0.2) < 0.015
            and abs(sum(n[c] for c in order[4:7]) / len(rows) - 0.15) < 0.01
        ):
            return {"train": set(order[7:]), "dev": set(order[4:7])}
    raise ValueError("Chromosome allocation failed")


def components(seqs):
    graph = Groups(len(seqs))
    forty = {}
    for i, s in enumerate(seqs):
        for pos in range(111):
            other = forty.setdefault(canon(s[pos : pos + 40]), i)
            if other != i:
                graph.join(other, i)
    del forty
    # At most 15 edits cannot disrupt all 16 disjoint length-9 tiles.
    inverted = co.defaultdict(list)
    for i, s in enumerate(seqs):
        twin = orientation(s)
        neighbors = set()
        for strand in (s, twin):
            for p in range(142):
                neighbors.update(inverted.get(strand[p : p + 9], ()))
        for j in neighbors:
            if graph.root(j) == graph.root(i):
                continue
            if any(
                Levenshtein.distance(seqs[j], orient, score_cutoff=15) <= 15
                for orient in (s, twin)
            ):
                graph.join(j, i)
        for tile in {s[p : p + 9] for p in range(0, 144, 9)}:
            inverted[tile].append(i)
    return graph


def restrict(rows):
    public = split_keys(rows)
    d = co.defaultdict(list)
    for s, c, pos, orf, uid in rows:
        d[canon(s)].append((c, pos, orf, uid))
    keys = sorted(d)
    graph = components(keys)
    seen = co.defaultdict(set)
    for i, s in enumerate(keys):
        seen[graph.root(i)].update(x[0] for x in d[s])
    blocks = Groups(len(keys))
    track = {}
    ordered = co.defaultdict(list)
    selected = {"train": [], "dev": []}
    for i, s in enumerate(keys):
        chroms = seen[graph.root(i)]
        if len(chroms) != 1:
            continue
        dest = next((key for key, v in public.items() if chroms <= v), None)
        if dest is None:
            continue
        blocks.join(i, graph.root(i))
        for c, pos, orf, uid in d[s]:
            blocks.join(i, track.setdefault((c, (pos - 1) // 10000), i))
            if orf:
                blocks.join(i, track.setdefault(orf, i))
            ordered[c].append((pos, i))
        selected[dest].append((s, c, i, sorted(t[-1] for t in d[s])))
    for records in ordered.values():
        records.sort()
        for (p, i), (q, j) in zip(records, records[1:]):
            if q - p < 150:
                blocks.join(i, j)
    return {
        dest: [(s, c, blocks.root(i), ids) for s, c, i, ids in items]
        for dest, items in selected.items()
    }


def build():
    data = acquire()
    eligible = restrict(collect(data))
    require(set(eligible) == {"train", "dev"})
    for j in (0, 1, 2):
        require(
            set(map(itemgetter(j), eligible["train"])).isdisjoint(
                map(itemgetter(j), eligible["dev"])
            )
        )
    ids = {uid for rows in eligible.values() for s, c, g, uids in rows for uid in uids}
    labels = {
        k: float(v)
        for k, v in table(
            data["probes"], columns=["ProbeUID", "LogRatio_Counts"], allow=ids
        )
    }
    check = {
        k: float(v)
        for k, v in table(
            data["soft"], "GSM355007", columns=["SEQUENCE", "COUNT"], allow=ids
        )
    }
    require(
        ids == labels.keys() == check.keys()
        and all(abs(labels[k] - check[k]) <= 1e-4 for k in ids)
    )
    del data
    manifest = {}
    outputs = {}
    for name, rows in eligible.items():
        original = "".join(f"{s}\t{c}\t{g}\t{','.join(u)}\n" for s, c, g, u in rows)
        outputs[name] = "".join(
            f"{s}\t{c}\t{g}\t{statistics.mean(labels[k] for k in u)!r}\n"
            for s, c, g, u in rows
        )
        manifest[name] = dict(
            n=len(rows),
            blocks=len(set(r[2] for r in rows)),
            chromosomes=dict(sorted(co.Counter(str(r[1]) for r in rows).items())),
            phase1_tsv=digest(original.encode()),
            sha256=digest(outputs[name].encode()),
        )
    lock = Path("data-lock.json")
    text = json.dumps(manifest, sort_keys=True, indent=2) + "\n"
    if lock.exists():
        require(text == lock.read_text())
    else:
        lock.write_text(text)
    ROOT.mkdir(exist_ok=True)
    for name, txt in outputs.items():
        (ROOT / (name + ".tsv")).write_text(txt)
    print(text)


if __name__ == "__main__":
    build()
