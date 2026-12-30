"""Reconstruct the frozen choice from aggregates only. No fitting or predictions."""

import csv
import hashlib
import io
import json
import math
from pathlib import Path
from metrics import best, digest, summarize


def read(p):
    return json.loads(Path(p).read_text())


def check(cond, why):
    if not cond:
        raise RuntimeError(why)


def consistent(path, body):
    p = Path(path)
    if p.exists():
        check(p.read_text() == body, "Stale or inconsistent artifact " + path)
    else:
        p.write_text(body)


def table(path, rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    consistent(path, stream.getvalue())


def audit():
    for path, value in read("fingerprint.json").items():
        check(digest(path) == value, path)
    src = Path("candidates.py").read_bytes()
    ids = ["ref"] + [f"{i:02}{s}" for i in range(1, 31) for s in "abc"]
    check({p.stem for p in Path("records").glob("*.json")} == set(ids), "ID coverage")
    audit_hash = hashlib.sha256()
    rows = []
    ledger = []
    for k in ids:
        p = Path("records") / (k + ".json")
        audit_hash.update(p.read_bytes())
        r = read(p)
        check(k == r["id"], k)
        check(
            hashlib.sha256(src[: r["source_bytes"]]).hexdigest() == r["program_sha256"],
            "source " + k,
        )
        out = r["evaluations"]
        check(
            len(out) == 4 and [v["n"] for v in out] == [2845, 2647, 2855, 1849],
            "fold sizes",
        )
        check(all(r[m] == s for m, s in summarize(out).items()), "metrics " + k)
        check(
            all(
                math.isfinite(row[m])
                for row in out
                for m in ("spearman", "pearson", "rmse")
            ),
            k,
        )
        d = out[3]
        ledger.append(
            dict(
                id=k,
                idea=r["hypothesis"],
                score=r["score"],
                mean_cv=r["cv"],
                fold1=out[0]["spearman"],
                fold2=out[1]["spearman"],
                fold3=out[2]["spearman"],
                dev=r["dev"],
                dev_pearson=d["pearson"],
                dev_rmse=d["rmse"],
                fit_s=d["fit_wall_s"],
                predict_s=d["predict_wall_s"],
                fit_cpu_s=d["fit_cpu_s"],
                predict_cpu_s=d["predict_cpu_s"],
                rss_kib=r["rss_kib"],
                model_bytes=d["model_bytes"],
                complexity=json.dumps(d["complexity"], sort_keys=True),
                elapsed_s=r["elapsed_s"],
                program_sha256=r["program_sha256"],
            )
        )
        rows.append(r)
    check(len(set((r["dev"], r["cv"]) for r in rows)) == len(rows), "duplicate outputs")
    check(r["source_bytes"] == len(src), "untracked suffix")
    ref = rows.pop(0)
    notes = list(map(json.loads, Path("decisions.jsonl").read_text().splitlines()))
    check(len(notes) == 30, "decisions")
    curve = []
    last = -1.0
    last_round = 0
    for i, note in enumerate(notes, 1):
        check(note["round"] == i, "order")
        here = rows[3 * i - 3 : 3 * i]
        top = best(here)
        record = best(rows[: i * 3])
        if record["score"] - last >= 0.0005:
            last = record["score"]
            last_round = i
        curve.append(
            dict(
                round=i,
                theme=note["theme"],
                winner=top["id"],
                cv=top["cv"],
                dev=top["dev"],
                score=top["score"],
                incumbent=record["id"],
                best_score=record["score"],
                best_cv=record["cv"],
                best_dev=record["dev"],
                rounds_without_progress=i - last_round,
                elapsed_s=max(r["elapsed_s"] for r in here),
            )
        )
    check(
        max(p["rounds_without_progress"] for p in curve) < 6, "audit structural probes"
    )
    table("ledger.csv", ledger)
    table("trajectory.csv", curve)
    winner = best(rows)
    alternate = best([r for r in rows if r is not winner])
    runs = [v for r in rows for v in r["evaluations"]]
    report = dict(
        author="B",
        task="GSM355007 Yeast ES_ 150nt",
        access=["train", "dev"],
        status="frozen",
        reason="30 rounds and 90 distinct valid proposals",
        candidate=winner["id"],
        score=winner["score"],
        runner_up=alternate["id"],
        gap=winner["score"] - alternate["score"],
        spearman_deltas=[
            a["spearman"] - b["spearman"]
            for a, b in zip(winner["evaluations"], ref["evaluations"])
        ],
        reference="ref",
        valid_candidates=len(rows),
        fits=len(runs),
        elapsed_to_last_proposal_s=max(r["elapsed_s"] for r in rows),
        candidate_fit_cpu_s=round(sum(v["fit_cpu_s"] for v in runs), 6),
        candidate_prediction_cpu_s=round(sum(v["predict_cpu_s"] for v in runs), 6),
        peak_worker_rss_kib=max(r["rss_kib"] for r in rows),
        max_streak=max(p["rounds_without_progress"] for p in curve),
        sha256={
            p: digest(p)
            for p in (
                "fingerprint.json",
                "candidates.py",
                "decisions.jsonl",
                "ledger.csv",
                "trajectory.csv",
                "freeze.py",
            )
        },
        records_concat_sha256=audit_hash.hexdigest(),
    )
    consistent("freeze.json", json.dumps(report, sort_keys=True, indent=2) + "\n")
    return report


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
