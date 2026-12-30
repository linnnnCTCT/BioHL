"""Phase 2C. Open outcomes once after verifying the Git commitment and private prediction bytes."""
import argparse
from io import BytesIO
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook

from freeze_predictions import LOCAL, RULES, aggregate, binary, cohorts, inputs, subsets, write_new
from prepare import HERE, PLAN, require, sha, start, git_file
from replay_dev import encode, git, verify_first_stage
import transport

LOCK = "ceed2cf6bed8f03137f1c2fddf4358ce15e4d52e"
DIGEST = "a2be8c37b7141ae343bc1943ff7f86b9776e878bff36c0128aa53227787b222b"
KAPLAN_NPY = "643985701b7a6c0f424453a26b4c38d72f504927cb68aaa3956c95507850714d"


def verify():
    verify_first_stage()
    pinned = git_file(LOCK, "v4/evaluation/predictions.lock.json")
    require(sha(pinned) == DIGEST and (HERE/"predictions.lock.json").read_bytes() ==
            pinned == (LOCAL/"predictions.lock.json").read_bytes(), "prediction commitment")
    lock = json.loads(pinned)
    require(lock["protocol"] == PLAN and lock["models"] == RULES, "scope")
    for k, digest in lock["evaluator_files"].items():
        require(sha((HERE/k).read_bytes()) == digest and
                (HERE/k).read_bytes() == git_file(LOCK, "v4/evaluation/"+k), k)
    for model, rev in RULES.items():
        require(sha(git_file(rev, "score.py")) == lock["rules_sha256"][model], model)
    rows, sets = cohorts()
    mask = subsets(sets["Schnepf"])
    require(sha(encode(mask)) == lock["schnepf_masks_sha256"], "subsets")
    require(set(sets) == set(lock["predictions"]) == set(lock["inputs"]), "coverage")
    predictions = {}
    for source, items in sets.items():
        metadata = inputs(items)
        require(metadata == lock["inputs"][source], "input identity")
        predictions[source] = {}
        for model in RULES:
            spec = lock["predictions"][source][model]
            b = (LOCAL/f"{source}-{model}.f64").read_bytes()
            w = (LOCAL/f"{source}-{model}.windows").read_bytes()
            require(sha(b) == spec["records_sha256"] and sha(w) == spec["windows_sha256"]
                    and spec["exact_repeat_reverse_order_and_reverse_complement"], "prediction mismatch")
            blocks = np.frombuffer(w, dtype="<f8").reshape(len(items), metadata["windows_per_record"])
            require(b == binary([aggregate(v.tolist()) for v in blocks]), "aggregation")
            v = np.frombuffer(b, dtype="<f8")
            if source == "Schnepf":
                require({k: sha(binary(v[ix])) for k, ix in mask.items()} == spec["subsets_sha256"],
                        "subset predictions")
            predictions[source][model] = v
    return rows, sets, predictions


def kaplan(rows):
    import data
    y, qc = data.outcomes(rows)
    stream = BytesIO()
    np.save(stream, np.array(y, dtype="<f8"), allow_pickle=False)
    require(sha(stream.getvalue()) == KAPLAN_NPY and qc["measured"] == 2412, "Kaplan target")
    return y, dict(qc, prior_npy_sha256=KAPLAN_NPY)


def schnepf(items):
    ws = load_workbook(transport.DIR/"schnepf.xlsx", data_only=True)["mmc2"]
    require([ws[x+"1"].value for x in "BCE"] == ["Name", "ddG", "sequence"], "headers")
    keys = {ws[f"B{i}"].value: i for i in range(2,49)}
    require(len(keys) == 47, "Data S1 unique IDs")
    y = []
    for k, (s,) in items.items():
        i = keys[k]
        require(s == ws[f"E{i}"].value.upper(), "Data S1 match")
        y.append(-float(ws[f"C{i}"].value))
    return y, dict(orientation="negative ddG", units="as deposited", native_length=147)


def chen(items):
    with ZipFile(transport.DIR/"npesupp.zip") as z:
        pdf = z.read("Final resubmission for supplementary information.pdf")
    require(sha(pdf) == transport.PDF, "Table S5 PDF")
    text = subprocess.check_output(
        ["pdftotext", "-layout", "-f", "19", "-l", "19", "-", "-"], input=pdf).decode()
    require("Table S5. Gibbs free energy" in text and "Table S6." in text, "S5 header")
    table = text.split("Table S6.")[0].replace("−", "-").replace("–", "-")
    y = {}
    for line in table.splitlines():
        if not line.strip().startswith("YNN"):
            continue
        k, rest = line.strip().split(maxsplit=1)
        require(k not in y and "±" in rest, "S5 row")
        y[k] = -float(rest.split("±")[0].replace(" ", ""))
    require(set(y) == set(items), "S1 versus S5 names")
    return [y[k] for k in items], dict(orientation="negative mean ddG vs 5S", units="kcal/mol")


def takasuka(items):
    t = ET.parse(transport.DIR/"motifPMC.xml").find(".//table-wrap[@id='T1']")
    rows = list(t.iter("tr"))
    y = []
    for k, seqs in items.items():
        row = rows[2*int(k)]
        label, seq, fold = ("".join(x.itertext()).strip() for x in row)
        require(label.startswith(k+". ") and seqs[0][:20] in seq, "T1 row identity")
        require("±" in fold, "T1 fold format")
        value = float(fold.split("±")[0].strip())
        require(value > 0, "fold must be positive")
        y.append(value)
    return y, dict(orientation="mean fold out-competition vs bulk DNA", units="ratio")


def release():
    rows, sets, _ = verify()
    receipt = dict(lock_commit=LOCK, commitment_sha256=DIGEST, measurements={}, failed={})
    write_new(LOCAL/"opened.json", encode(dict(lock=LOCK, sha256=DIGEST)))
    readers = {"Kaplan": lambda _: kaplan(rows), "Schnepf": schnepf, "Chen": chen,
               "Takasuka": takasuka}
    for name, read in readers.items():
        try:
            y, qc = read(sets[name])
            require(len(y) == len(sets[name]) and np.isfinite(y).all(), "incomplete outcome")
            raw = binary(y)
            write_new(LOCAL/f"{name}.outcome", raw)
            receipt["measurements"][name] = dict(n=len(y), outcome_sha256=sha(raw), **qc)
        except Exception as exc:
            # No retry or replacement of a failed endpoint. Private details only.
            receipt["failed"][name] = type(exc).__name__
            print(name, repr(exc), file=sys.stderr)
    write_new(LOCAL/"release.json", encode(receipt))
    print(encode(receipt).decode(), end="")


def verified_data():
    rows, sets, pred = verify()
    receipt = json.loads((LOCAL/"release.json").read_bytes())
    require(receipt["lock_commit"] == LOCK and receipt["commitment_sha256"] == DIGEST,
            "receipt")
    require(set(receipt["measurements"]) | set(receipt["failed"]) == set(sets), "coverage")
    obs = {}
    for name, qc in receipt["measurements"].items():
        b = (LOCAL/f"{name}.outcome").read_bytes()
        require(sha(b) == qc["outcome_sha256"] and len(b) == 8*len(sets[name]), "outcome")
        obs[name] = np.frombuffer(b, dtype="<f8")
    return rows, sets, pred, obs, receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_dir", type=Path)
    args = parser.parse_args()
    start(args.private_dir)
    release()
