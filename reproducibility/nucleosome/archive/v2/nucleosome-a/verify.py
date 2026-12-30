"""Run the entry points or replay particular immutable candidate specifications."""

import argparse
from search import read, records, spec_for, program, measure, order, digest, brief
from metrics import scores, cohort, assign
import numpy as np
import policy
from prepare import orientation
from features import DNA
import dataclasses
import hashlib
import subprocess


def compare(current, stored):
    for part in ("dev", "cv"):
        for k, v in current[part].items():
            np.testing.assert_allclose(v, stored[part][k], atol=1e-10, rtol=0)
    for a, b in zip(current["folds"], stored["folds"], strict=True):
        for k, v in a.items():
            np.testing.assert_allclose(v, b[k], atol=1e-10, rtol=0)


def ledger():
    policy.verify()
    rows = records()
    assert len(rows) == 94
    assert (
        len({(r["spec"]["blocks"], r["spec"]["alpha"], r["spec"]["fit"]) for r in rows})
        == 94
    )
    best = -2.0
    for i in range(31):
        record = read(f"logs/r{i:02d}.json")
        batch = [r for r in rows if int(r["id"][:2]) == i]
        assert len(batch) == (3 if i else 4)
        assert min(batch, key=order)["id"] == record["best"]
        assert program(i).plan == record["plan"]
        if i:
            candidates = [r for r in rows if 1 <= int(r["id"][:2]) <= i]
            lead = min(candidates, key=order)
            assert lead["id"] == record["leader"]
            if lead["S"] >= best + 0.001:
                stale = 0
                best = lead["S"]
            else:
                stale += 1
            assert stale == record["stale"]
        for r in batch:
            assert dataclasses.asdict(spec_for(r["id"])) == r["spec"]
            assert abs(r["cv"]["rho"] - np.mean([v["rho"] for v in r["folds"]])) < 1e-12
            assert r["S"] == 0.5 * (r["cv"]["rho"] + r["dev"]["rho"])
            for k in (
                "PROTOCOL.md",
                "metrics.py",
                "data-lock.json",
                f"rounds/r{i:02d}.py",
            ):
                assert r["code"][k] == digest(k)
    assert lead["id"] == policy.ID == read("frozen.json")["winner"]
    print("94 ledger records, 30 round decisions, hashes and frozen selection verified")
    return rows


def history(rows):
    # Local history of this isolated project only. Works in a full clone of A.
    for path in ["features.py", "learn.py", "search.py"]:
        revisions = subprocess.check_output(
            ["git", "log", "HEAD", "--format=%H", "--", path], text=True
        ).splitlines()
        hashes = {
            hashlib.sha256(
                subprocess.check_output(["git", "show", rev + ":" + path])
            ).hexdigest()
            for rev in revisions
        }
        assert all(r["code"][path] in hashes for r in rows)
    print("All historical program digests found in the A commit history")


def check_api(rows):
    s, c, _ = cohort("train")
    d, _, y = cohort("dev")
    folds = assign(c)
    assert not any(set(c[folds == i]) & set(c[folds != i]) for i in range(3))
    for batch in ([], ["A" * 149], ["A" * 149 + "N"]):
        try:
            DNA(batch)
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid DNA accepted")
    try:
        cohort("invalid")
    except ValueError:
        pass
    else:
        raise AssertionError("Partition gate")
    z = s[::211]
    a, b = DNA(z), DNA([orientation(v) for v in z])
    keys = {v.split(":")[0] for r in rows for v in r["spec"]["blocks"].split()}
    for key in sorted(keys):
        np.testing.assert_allclose(
            a.block(key), b.block(key), atol=1e-8, rtol=1e-9, err_msg=key
        )
    print(len(keys), "strand-invariant design blocks checked")
    model = policy.fit_locked()
    dev = policy.predict(model, d)
    actual = scores(y, dev)
    for k, v in actual.items():
        np.testing.assert_allclose(
            v, read("logs/30b.json")["dev"][k], atol=1e-10, rtol=0
        )
    rc = policy.predict(model, [orientation(v) for v in d])
    np.testing.assert_allclose(dev, rc, atol=1e-9, rtol=0)
    np.testing.assert_allclose(
        dev, policy.predict(model, d[::-1])[::-1], atol=1e-9, rtol=0
    )
    singles = np.array([policy.predict(model, [v])[0] for v in d[::97]])
    np.testing.assert_allclose(dev[::97], singles, atol=1e-9, rtol=0)
    print(
        "Verified training, development, strand, batch order and single-query API",
        actual,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--history", action="store_true")
    p.add_argument("--replay", nargs="+", metavar="ID")
    p.add_argument("--ledger-only", action="store_true")
    args = p.parse_args()
    rows = ledger()
    if args.history:
        history(rows)
    if args.replay:
        byid = {r["id"]: r for r in rows}
        for key in list(byid) if args.replay == ["all"] else args.replay:
            expected = byid[key]
            got = measure(key, {})
            brief(got)
            compare(got, expected)
    elif not args.ledger_only:
        check_api(rows)


if __name__ == "__main__":
    main()
