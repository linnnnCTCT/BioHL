"""Phase 2B: keep every prediction private, publish ordered binary64 digests before labels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import struct
import sys

from check_failures import replay_failed
import evaluate
from prepare import HERE, ROOT, PLAN, RULE, git_file, require, sha, start
from replay_dev import CODE, FROZEN, PHASE1, PINS, encode, history
import transport

LOCAL = Path("phase2")
RULES = {"V3": RULE, "V4": FROZEN}
LOCK_PARTS = ["PROTOCOL.md", "dev.lock.json", "transport.lock.json", "evaluate.py",
              "prepare.py", "transport.py", "replay_dev.py", "check_failures.py",
              "author.lock.json", "REVIEW.md", "freeze_predictions.py"]
LEGACY_PIN = "3ef099326591d6ea39a925cc60a11e0d6789b35bf997bc6ef3d1b0244d8ba9dc"


def binary(values):
    require(all(math.isfinite(v) for v in values), "numeric contract")
    return struct.pack(f"<{len(values)}d", *values)


def aggregate(v):
    if len(v) == 1:
        return v[0]
    peak = max(v)
    return peak + math.log(math.fsum(math.exp(x-peak) for x in v) / len(v))


def subsets(names):
    masks = {"natural29": [i for i, name in enumerate(names) if name.startswith("Dmel")],
             "all37": list(range(len(names))),
             "without601": [i for i, name in enumerate(names) if name != "601_dpl"]}
    require(list(map(len, masks.values())) == [29, 37, 36], "Schnepf subsets")
    return masks


def cohorts():
    import data
    dev = json.loads((HERE/"dev.lock.json").read_bytes())
    prior = json.loads((HERE/"transport.lock.json").read_bytes())
    for name, (_, digest) in dev["source_files_and_sha256"].items():
        require(data.sha(data.RAW/name) == digest, name)
    for name, part in dev["partitions"].items():
        require(data.sha(data.ROOT/(name+".tsv")) == part["sha256"], name)
    for name, file in (("split", "audit"), ("leakage", "leakage")):
        require(data.sha(data.ROOT/(file+".json")) ==
                dev["checked_files_sha256"]["nucleosome/results/"+name+".json"], name)
    transport.fetch()
    rows = data.load("test")
    a = {k: (s,) for k, s in transport.schnepf().items() if len(s) == 147}
    b = transport.chen()
    c = {k: v for k, v in transport.takasuka().items() if k not in {"2", "3", "4"}}
    require(transport.digest(a) == prior["schnepf"]["input_sha256"], "native external")
    for name, items in [("Chen", b), ("Takasuka", c)]:
        lock = prior["exploratory"][name]
        require(transport.digest(items) == lock["input_sha256"]
                and len(items) == lock["kept"] and transport.components(items) == lock["groups"], name)
    return rows, {"Kaplan": {str(i): (s,) for i, (s, *_) in enumerate(rows)},
                  "Schnepf": a, "Chen": b, "Takasuka": c}


def flatten(cohort):
    return [s for windows in cohort.values() for s in windows]


def inputs(cohort):
    seqs = flatten(cohort)
    sizes = {len(w) for w in cohort.values()}
    require(len(sizes) == 1 and len({len(s) for s in seqs}) == 1, "inconsistent input")
    return dict(n=len(cohort), windows_per_record=sizes.pop(), length=len(seqs[0]),
                ordered_dna_lf_sha256=sha("".join(s+"\n" for s in seqs).encode("ascii")))


def one(model, cohort, windows):
    scores = evaluate.predict(git_file(RULES[model], "score.py"), flatten(cohort))
    raw = binary(scores)
    values = [aggregate(scores[i:i+windows]) for i in range(0, len(scores), windows)]
    require(len(values) == len(cohort), "cohort size")
    return raw, values


def write_new(path, content):
    with path.open("xb") as f:
        f.write(content)


def run():
    selection = history()
    checks = replay_failed(selection["rounds"])
    checked = Path("author-verified.json").read_bytes()
    require(checked == (HERE/"author.lock.json").read_bytes(), "development replay missing")
    report = json.loads(checked)
    require(report["valid_dev_evaluations"] == 31 and report["selected_round"] == 28
            and report["freeze"] == FROZEN and report["winning_code"] == CODE
            and report["final_synthetic_passes"] == 583, "replay gate")
    old = (ROOT/"v3/evaluation/predictions.lock.json").read_bytes()
    require(sha(old) == LEGACY_PIN, "V3 prior lock")
    historical = json.loads(old)["datasets"]
    rows, sets = cohorts()
    mask = subsets(sets["Schnepf"])
    evidence = dict(protocol=PLAN, phase_one=PHASE1, author_freeze=FROZEN, winning_code=CODE,
                    evaluator_files={k: sha((HERE/k).read_bytes()) for k in LOCK_PARTS},
                    author_files=PINS, synthetic_assertion_replay=checks, models=RULES,
                    rules_sha256={k: sha(git_file(v, "score.py")) for k,v in RULES.items()},
                    kaplan_tsv_sha256=sha(Path("local/test.tsv").read_bytes()),
                    schnepf_masks_sha256=sha(encode(mask)), inputs={k: inputs(v) for k,v in sets.items()},
                    format="Ordered IEEE-754 binary64 little endian, unrounded, no header")
    LOCAL.mkdir(mode=0o700)
    write_new(LOCAL/"before.json", encode(evidence))
    commits = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {(name, rule): pool.submit(one, rule, cohort,
                                        evidence["inputs"][name]["windows_per_record"])
                for name, cohort in sets.items() for rule in RULES}
        for (name, rule), task in jobs.items():
            raw, values = task.result()
            raw_hash = sha(raw)
            value_hash = sha(binary(values))
            if rule == "V3" and name in ("Kaplan", "Schnepf"):
                earlier = historical["test" if name == "Kaplan" else "external"]
                require(earlier["ordered_dna_lf_sha256"] ==
                        evidence["inputs"][name]["ordered_dna_lf_sha256"]
                        and value_hash == earlier["scores_raw_f64le_sha256"], "historical prediction")
            write_new(LOCAL/f"{name}-{rule}.windows", raw)
            write_new(LOCAL/f"{name}-{rule}.f64", binary(values))
            entry = dict(windows_sha256=raw_hash, records_sha256=value_hash,
                         exact_repeat_reverse_order_and_reverse_complement=True)
            if name == "Schnepf":
                entry["subsets_sha256"] = {s: sha(binary([values[i] for i in ix]))
                                          for s, ix in mask.items()}
            commits.setdefault(name, {})[rule] = entry
            print("Prediction digest sealed", name, rule, file=sys.stderr, flush=True)
    result = {**evidence, "predictions": commits}
    write_new(LOCAL/"predictions.lock.json", encode(result))
    print(sha(encode(result)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_dir", type=Path)
    start(p.parse_args().private_dir)
    run()
