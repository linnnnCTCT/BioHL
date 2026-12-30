"""Private custodian replay. Read numeric GEO fields only for the fixed development IDs."""
import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import zipfile
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import evaluate

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LEGACY = ROOT / "nucleosome"
RULE = "986f89de3d9ca42b3f851f198e1b3052d94e479f"
PLAN = "30c35f0a24e54394c809ae068aab9c1c8f056854"
PINS = {
    "nucleosome/data.py": "f94c4010db264670e87062047b6c7e47659b99dddf1e3c770990b75d98454296",
    "nucleosome/audit.py": "f343ba40833f5483c73ed34f0a8355df3736bde8fd7b29fb732b8b94b4707b04",
    "nucleosome/results/split.json": "c3def60fe2c5bfbf4c899947995a7a5aeeea79f809b63c45f101d33c90ea490f",
    "nucleosome/results/leakage.json": "ce6937d9ea8cac6c7e8bd317b1834f02f34ad1331bc41d2c5fa9d566073a1fef",
    "v3/author/score.py": "80797ad6208e6d9f47f1616c4dbea09389e8c806aedee67c8f5abc6a694f3071",
    "v4/evaluation/PROTOCOL.md": "2ca0d3aef3ff0cc1db784739f599370ca771bf641b6f8da902a3ce3f534666aa",
}
ARCHIVE = "nucleosome-v4-dev-only.zip"


def require(ok, what):
    if not ok:
        raise ValueError(what)


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def git_file(rev, path):
    return subprocess.check_output(["git", "show", f"{rev}:{path}"], cwd=ROOT)


def start(folder):
    os.umask(0o077)
    folder = folder.resolve()
    require(not folder.is_relative_to(ROOT), "choose a private folder outside this checkout")
    folder.mkdir(parents=True, exist_ok=True)
    for name, expected in PINS.items():
        require(sha((ROOT / name).read_bytes()) == expected, name)
    require(sha(git_file(RULE, "score.py")) == PINS["v3/author/score.py"], "V3 reference")
    require(git_file(PLAN, "v4/evaluation/PROTOCOL.md") == (HERE / "PROTOCOL.md").read_bytes(),
            "protocol commit")
    os.chdir(folder)
    sys.path.insert(0, str(LEGACY))
    return folder


def make_dev(rows, y):
    require(len(rows) == len(y) == 1849 and all(map(math.isfinite, y)), "dev labels")
    require(all("," not in ids for *_, ids in rows), "unexpected dev duplicate")
    records = sorted(("D" + sha(("nuc-v4-dev/" + row[0]).encode("ascii"))[:24],
                      row[0], v) for row, v in zip(rows, y, strict=True))
    payload = ("id\tsequence\tlog_ratio_counts\n" +
               "".join(f"{key}\t{s}\t{v!r}\n" for key, s, v in records)).encode("ascii")
    ids_hash = sha("".join(key + "\n" for key, _, _ in records).encode("ascii"))
    require(ids_hash == evaluate.ID_SHA256 and sha(payload) == evaluate.DEV_SHA256, "dev pins")
    return payload


def members(payload):
    files = {"dev.tsv": payload, "DEVELOPMENT.md": (HERE / "DEVELOPMENT.md").read_bytes(),
             "evaluate.py": (HERE / "evaluate.py").read_bytes()}
    files["SHA256SUMS"] = "".join(f"{sha(files[n])}  {n}\n" for n in sorted(files)).encode()
    return files


def package(folder, files):
    # Fixed date is a ZIP reproducibility detail, not a release timestamp.
    archive = folder / ARCHIVE
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        build = Path(tmp) / ARCHIVE
        with zipfile.ZipFile(build, "x") as z:
            for name, body in sorted(files.items()):
                info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
                info.create_system = 3
                info.external_attr = 0o100600 << 16
                z.writestr(info, body, compress_type=zipfile.ZIP_STORED)
        with zipfile.ZipFile(build) as z:
            require(z.testzip() is None and z.namelist() == sorted(files), "archive members")
            for name, body in files.items():
                require(z.read(name) == body, "archive mismatch")
            z.extractall(tmp)
        checked = json.loads(subprocess.check_output(
            [sys.executable, "-I", "-B", "-S", "evaluate.py", "--check"], cwd=tmp))
        require(checked["evaluator_sha256"] == sha(files["evaluate.py"]), "evaluator digest")
        if archive.exists():
            require(archive.read_bytes() == build.read_bytes(), "refusing to overwrite different ZIP")
        else:
            build.rename(archive)
    return {"zip_sha256": sha(archive.read_bytes()), "bytes": archive.stat().st_size,
            "members": {name: sha(body) for name, body in files.items()}}


def pair_qc(rows, y, kind):
    bins = defaultdict(list)
    for i, (s, *_) in enumerate(rows):
        counts = tuple(s.count(b) for b in "ACGT")
        key = min(counts, counts[::-1]) if kind == "same_acgt_rc" else sum(counts[1:3])
        bins[key].append(i)
    pairs = ties = 0
    touched = set()
    for group in bins.values():
        for i, j in combinations(group, 2):
            if y[i] == y[j]:
                ties += 1
            else:
                pairs += 1
                touched.update((i, j))
    return dict(pairs=pairs, outcome_ties=ties, sequences=len(touched),
                blocks=len({rows[i][2] for i in touched}))


def prepare(folder):
    import audit
    import data
    data.fetch()
    rows, meta = data.metadata()
    parts = data.split(rows, meta)
    for name, body in (("audit", meta), ("leakage", audit.audit())):
        file = data.ROOT / (name + ".json")
        data.dump(file, body)
        key = "split" if name == "audit" else name
        require(sha(file.read_bytes()) == PINS[f"nucleosome/results/{key}.json"], key)
    ids = {k: {u for *_, uu in values for u in uu.split(",")} for k, values in parts.items()}
    require(not any(a & b for a, b in combinations(ids.values(), 2)), "cross-partition UID")
    dev = data.load("dev")
    y, concordance = data.outcomes(dev)
    require(concordance["soft_abs_max"] == 0 and len(set(y)) == 333, "dev cross-check")
    payload = make_dev(dev, y)
    return dict(protocol_commit=PLAN, rule_commit=RULE, source_files_and_sha256=data.FILES,
                checked_files_sha256=PINS, partitions=meta["partitions"], uid_intersection=0,
                dev_pairing=concordance, dev_distinct_values=len(set(y)),
                original_dev_uid_sha256=sha("".join(u+"\n" for u in sorted(ids["dev"])).encode()),
                anonymous_dev_id_sha256=evaluate.ID_SHA256,
                diagnostics={k: pair_qc(dev, y, k) for k in ("same_gc", "same_acgt_rc")},
                archive=package(folder, members(payload)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_dir", type=Path)
    args = parser.parse_args()
    report = prepare(start(args.private_dir))
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
