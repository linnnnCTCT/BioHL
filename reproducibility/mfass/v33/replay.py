"""Offline archive checks and reconstruction of the MFASS V33 benchmark."""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PARTS = {"FIT": "train", "DEV": "valid", "TEST": "test"}
CHROMS = {"FIT": "1 4 7 8 10 13 15", "DEV": "2 5 11 14 17 20 22 X",
          "TEST": "3 6 9 12 16 18 19 21"}
COUNTS = {"FIT": (8565, 301), "DEV": (9664, 358), "TEST": (9275, 381)}


def require(ok, context):
    if not ok:
        raise ValueError(context)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_json(rel):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def read_csv(rel, fields=None):
    with (ROOT / rel).open(encoding="utf-8", newline="") as fh:
        parser = csv.DictReader(fh, strict=True)
        if fields is not None:
            require(parser.fieldnames == fields, "Unexpected columns in " + rel)
        rows = list(parser)
    require(all(None not in r and None not in r.values() for r in rows), rel)
    return rows


def check_local():
    paths = set()
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        h, name = line.split("  ", 1)
        file = ROOT / name
        require(not file.is_symlink() and file.resolve().is_relative_to(ROOT)
                and name not in paths and sha(file.read_bytes()) == h, name)
        paths.add(name)
    require({"replay.py", "archive/provenance.json", "archive/score.py",
             "data/sources.json", "data/splits.csv"} <= paths, "Release inventory")
    provenance = read_json("archive/provenance.json")
    for name, h in provenance["published_archive_members_sha256"].items():
        require(sha((ROOT / "a29" / name).read_bytes()) == h, name)
    require(sha((ROOT / "archive/score.py").read_bytes()) ==
            provenance["original_scorer_sha256"], "scorer checksum")
    require(sha((ROOT / "archive/final-aggregate.json").read_bytes()) ==
            provenance["original_final_aggregate_sha256"], "formal result checksum")
    split = read_csv("data/splits.csv", ["id", "split"])
    require(len(split) == len({r["id"] for r in split}) == 27504, "Split coverage")
    require(all(r["split"] in PARTS and re.fullmatch(r"ENSE[0-9]+_[0-9]+", r["id"])
                for r in split), "Public author identifiers")
    ids = {s: [r["id"] for r in split if r["split"] == s] for s in PARTS}
    scores = {}
    for s, values in ids.items():
        require(len(values) == COUNTS[s][0], s + " size")
        if s == "FIT":
            continue
        name = "data/A29_" + s + ".csv"
        require(sha((ROOT / name).read_bytes()) ==
                provenance["predictions"][s]["public_csv_sha256"], s + " score hash")
        rows = read_csv(name, ["id", "score"])
        require([r["id"] for r in rows] == values, s + " score IDs and order")
        require(all(math.isfinite(float(r["score"])) for r in rows), "Nonfinite score")
        scores[s] = {r["id"]: r["score"] for r in rows}
    history = read_csv("history/candidates.csv")
    require(len(history) == 91 and {r["candidate"] for r in history} ==
            {"P00"} | {f"{a}{n:02d}" for a in "ABC" for n in range(1,31)}, "DEV ledger")
    require([r["candidate"] for r in history if r["entered_TEST"] == "yes"] == ["A29"],
            "Formal scope")
    require(all(math.isfinite(float(r["dev_ap"])) for r in history), "DEV AP")
    print(f"Integrity OK: {len(paths)} files, 27,504 public IDs, 18,939 archived scores,"
          " 90 candidates plus P00.")
    return provenance, ids, scores


def validate_source(path, spec):
    require(path.is_file() and path.stat().st_size == spec["bytes"]
            and sha(path.read_bytes()) == spec["sha256"], "Check source " + path.name)


def sources(cache, fetch=False):
    require(not cache.resolve().is_relative_to(ROOT), "Use a data directory outside this release")
    if fetch:
        from urllib.request import urlopen
        cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    for name, spec in read_json("data/sources.json").items():
        path = cache / name
        if fetch and not path.exists():
            from urllib.parse import urlsplit
            parsed = urlsplit(spec["url"])
            require(parsed.scheme == "https" and parsed.hostname in
                    ("raw.githubusercontent.com", "storage.googleapis.com"), "Source URL")
            with urlopen(spec["url"], timeout=120) as response:
                require(response.status == 200, "Unexpected HTTP status")
                data = response.read(spec["bytes"] + 1)
            require(len(data) == spec["bytes"] and sha(data) == spec["sha256"],
                    "Source mismatch " + name)
            with path.open("xb") as out:
                out.write(data)
        validate_source(path, spec)
    print("Verified all three source files by length and SHA-256.")


def reconstruct(cache, provenance, ids):
    import numpy as np
    import pandas as pd
    cols = ("id ensembl_id category chr snp_position_hg38_1based ref_allele alt_allele "
            "v2_dpsi v2_index v2_index_R1 v2_index_R2 nat_v2_index nat_seq original_seq "
            "rel_position intron1_len intron2_len exon_len strand").split()
    raw = pd.read_csv(cache / "MFASS", sep="\t", usecols=cols, low_memory=False,
                      float_precision="round_trip")
    require(len(raw) == 32669 and raw.id.is_unique, "Original source IDs")
    wt = raw.loc[raw.category == "natural"].set_index("ensembl_id")
    require(wt.index.is_unique and wt.v2_index.ge(.50).all(), "Reference population")
    eligible = ((raw.category == "mutant") & raw.nat_v2_index.ge(.50)
                & np.isfinite(raw.v2_dpsi))
    m = raw.loc[eligible].copy()
    aligned = wt.loc[m.ensembl_id]
    delta = sum(m["v2_index_" + i].to_numpy() - aligned["v2_index_" + i].to_numpy()
                for i in ("R1", "R2")) / 2
    require(np.max(np.abs(delta - m.v2_dpsi.to_numpy())) < 1e-12, "Paired v2 delta")
    require(len(m) == 27733 and (m.v2_dpsi <= -.50).sum() == 1050, "Original cohort")
    coord = m.snp_position_hg38_1based
    require((coord == coord.astype(int)).all(), "GRCh38 position")
    m["variant_id"] = (m.chr + "_" + coord.astype(int).astype(str) + "_" +
                       m.ref_allele + "_" + m.alt_allele)
    ag = pd.read_feather(cache / "AlphaGenome", columns=[
        "variant_id", "subset", "target", "prediction", "output_type", "metric_name"])
    require(len(ag) == 27504 and ag.variant_id.is_unique and not ag.isna().any().any(),
            "Official predictions")
    require(ag.metric_name.eq("all_tissues_auprc").all() and
            ag.output_type.eq("SPLICE_SITES_LOGITS;SPLICE_SITE_USAGE;SPLICE_JUNCTIONS").all(),
            "Official output type")
    m = m.merge(ag, on="variant_id", validate="one_to_one", sort=False)
    require(len(m) == len(ag) and (m.target == (m.v2_dpsi <= -.50)).all(),
            "One-to-one matching and label agreement")
    ann = pd.read_csv(cache / "AuthorAnnotations", sep="\t",
                      usecols=["id", "external_gene_name", "ensembl_gene_id"])
    m = m.merge(ann, on="id", how="left", validate="one_to_one", sort=False)
    m["left"] = np.where(m.strand == "+", m.intron1_len, m.intron2_len).astype(int)
    m["right"] = m.left + m.exon_len.astype(int)
    m["pos"] = m.rel_position.astype(int) - 1
    require(m.groupby("ensembl_id").subset.nunique().max() == 1, "Exons cross split")
    sets = {}
    for s, subset in PARTS.items():
        mask = m.subset == subset
        require(mask.equals(m.chr.isin({"chr"+v for v in CHROMS[s].split()})), s+" chromosomes")
        q = m.loc[mask].sample(frac=1, random_state=21030).copy()
        require(list(q.id) == ids[s] and (len(q), q.target.sum()) == COUNTS[s], s+" members")
        fingerprint = sha(("\n".join(sorted(q.variant_id))+"\n").encode())
        require(fingerprint == provenance["splits"][s]["members_sha256"], s+" fingerprint")
        sets[s] = q
    return m, sets


def grouped(m, evaluation, expected):
    # Recreate the original connected components using public exon representatives.
    import numpy as np
    names = sorted(m.ensembl_id.unique())
    parent = {x:x for x in names}
    require(len(parent) == 2170, "Exon count")
    def root(x):
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def union(x, y):
        a, b = root(x), root(y)
        parent[max(a,b)] = min(a,b)
    for field in ("external_gene_name", "ensembl_gene_id"):
        for _, group in m.dropna(subset=[field]).groupby(field):
            refs = group.ensembl_id.unique()
            for v in refs[1:]:
                union(refs[0], v)
    edges = read_csv("data/similar_exons.csv")
    require(len(edges) == 6, "Historical similarity edges")
    for r in edges:
        require(int(r["edit_distance_capped_at_35"]) <= 34 or int(r["shared_40"]) == 1,
                "Connected component criterion")
        union(r["exon_a"], r["exon_b"])
    groups = [root(x) for x in evaluation.ensembl_id]
    require(sha(("\n".join(groups)+"\n").encode()) == expected["cluster_order_sha256"]
            and len(set(groups)) == expected["clusters"], "Cluster membership or order")
    return np.array(groups)


def verify_edges(m):
    refs = m.sort_values("ensembl_id").drop_duplicates("ensembl_id")
    names = list(refs.ensembl_id)
    require(len(names) == 2170 and refs.nat_seq.str.len().eq(170).all(), "Backgrounds")
    with tempfile.TemporaryDirectory() as temp:
        binary = str(Path(temp) / "overlap")
        subprocess.run(["c++","-O3","-std=c++17","-fopenmp",str(ROOT / "archive/overlap.cpp"),
                        "-o",binary], check=True, timeout=120)
        proc = subprocess.run([binary], input="\n".join(refs.nat_seq)+"\n",
                              text=True, stdout=subprocess.PIPE, check=True, timeout=900)
    got = []
    for line in proc.stdout.splitlines():
        i,j,d,k = map(int,line.split())
        got.append((names[i], names[j], str(d), str(k)))
    archived = read_csv("data/similar_exons.csv",
                        ["exon_a","exon_b","edit_distance_capped_at_35","shared_40"])
    require(got == [tuple(x.values()) for x in archived], "Similarity edges")
    print("Original grouping code matched all six links among 2,353,365 background pairs.")


def inputs(q, fit=False):
    out = io.StringIO(newline="")
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["row_id","wt","obs","pos","left","right"] +
                    (["delta","sdv"] if fit else []))
    for r in q.itertuples():
        writer.writerow([r.id, r.nat_seq, r.original_seq, r.pos, r.left, r.right]
                        + ([format(r.v2_dpsi, ".17g"), int(r.target)] if fit else []))
    return out.getvalue().encode()


def check_reconstruction(m, sets, provenance):
    require(sha(inputs(sets["FIT"], fit=True)) == provenance["splits"]["FIT"]["public_id_fields_sha256"],
            "FIT fields differ after public-ID substitution")
    groups = {s: grouped(m, q, provenance["splits"][s]) for s,q in sets.items()}
    print("Matched original and official cohorts, every split ID, FIT fields and cluster order.")
    return groups


def replay_dev(q, archive):
    # DEV only. No TEST inference, training or candidate search.
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        (tmp / "INPUT.tsv").write_bytes(inputs(q))
        subprocess.run([sys.executable, "-E", "-s", "-B", "-S", str(ROOT / "a29/predict.py"),
                        "--input", "INPUT.tsv", "--output", "PRED.tsv"], cwd=tmp, check=True,
                       timeout=600)
        with (tmp / "PRED.tsv").open(newline="", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t", strict=True)
            require(reader.fieldnames == ["row_id","score"], "Prediction header")
            values = list(reader)
        require(len(values) == len(archive) and
                [(r["row_id"],r["score"]) for r in values] == list(archive.items()),
                "DEV differs from original score strings or order")
    print("DEV replay: 9,664 of 9,664 public ID and score strings matched exactly.")


def audit(sets, groups, scores, provenance):
    import numpy as np
    from sklearn.metrics import average_precision_score
    from archive.score import ap, paired
    # Pure metric functions only. Never invoke the formal evaluator or its command line.
    dev = sets["DEV"]
    require(abs(ap(dev.target.to_numpy(dtype=np.int64), np.array(
        [float(scores["DEV"][i]) for i in dev.id])) - provenance["archived_DEV_AP"]) < 1e-12,
        "DEV AP")
    q = sets["TEST"]
    values = np.array([float(scores["TEST"][i]) for i in q.id])
    y = q.target.to_numpy(dtype=np.int64)
    ref = q.prediction.to_numpy(dtype=float)
    a, b = ap(y, values), ap(y, ref)
    observed = [a, b, a-b]
    historical = read_json("archive/final-aggregate.json")
    for value, name in zip(observed, ["AP","reference_AP","paired_AP_difference"]):
        require(abs(value - historical[name]) < 1e-12, name)
    for x, value in [(values, a),(ref, b)]:
        require(abs(average_precision_score(y,x) - value) < 1e-12, "AP cross-check")
    interval = paired(y, values, ref, groups["TEST"])
    for key, value in historical["cluster_bootstrap"].items():
        require(np.allclose(interval[key],value,rtol=0,atol=1e-12), "Bootstrap "+key)
    print(json.dumps({"mode":"archived score arithmetic only","n":len(y),
                      "positive":int(y.sum()),"prevalence":float(y.mean()),
                      "A29_AP":a,"archived_AlphaGenome_AP":b,"difference":a-b,
                      "paired":interval}, sort_keys=True,allow_nan=False))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["check","fetch","reconstruct","dev","audit","edges"])
    p.add_argument("--cache", type=Path, help="External directory containing pinned public files")
    args = p.parse_args()
    os.umask(0o077)
    provenance, ids, scores = check_local()
    if args.action == "check":
        return
    if args.cache is None:
        p.error("--cache required for this action")
    sources(args.cache, args.action == "fetch")
    if args.action == "fetch":
        return
    m, sets = reconstruct(args.cache, provenance, ids)
    groups = check_reconstruction(m, sets, provenance)
    if args.action == "edges":
        verify_edges(m)
    elif args.action == "dev":
        replay_dev(sets["DEV"], scores["DEV"])
    elif args.action == "audit":
        audit(sets, groups, scores, provenance)


if __name__ == "__main__":
    main()
