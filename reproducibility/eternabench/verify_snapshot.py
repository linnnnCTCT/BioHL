"""Audit this V15 export offline. Does not import the experiment or handle any assay rows."""
import argparse
import ast
import base64
import csv
import hashlib
import io
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
LOCK = "38e66a1312a944352667fb6d5111a80f18a3cf02c1100ec17cce79893df5c75c"
PIN = "5c3e9ecdc6919de9f81426814d6a59320bfd67dc7bf9f06bc728eee612cb3fdd"
TIP = "7fcdb9568de896b7d5aca94f906306b8d3ea0b7c664bf9fccec9a284f15af502"
END = "ddb5cdeb3803ecae67d8f12050acd45acaf2e4affa384df1f4b9704e15ed259a"


def check(ok, message):
    if not ok:
        raise SystemExit("FAIL " + str(message))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def ref(data):
    return {"bytes": len(data), "sha256": digest(data)}


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verification-key", type=Path, help="Independently held original public verification file")
    args = ap.parse_args()
    blobs = {}
    for entry in (ROOT / "SHA256SUMS").read_text(encoding="utf8").splitlines():
        checksum, name = entry.split("  ", 1)
        path = ROOT / name
        check(re.fullmatch(r"[a-zA-Z0-9_./-]+", name) and ".." not in name and
              name not in blobs and not path.is_symlink() and path.resolve().is_relative_to(ROOT), name)
        data = path.read_bytes()
        check(digest(data) == checksum, name)
        blobs[name] = data
        if name.endswith(".py") or name.endswith("rejected_C12/source.txt"):
            ast.parse(data, filename=name)
    check(len(blobs) == 76, "manifest size")
    key = None
    if args.verification_key:
        pub = args.verification_key.read_bytes()
        check(digest(pub) == PIN, "unexpected public key fingerprint")
        from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
        key = Ed25519PublicKey.from_public_bytes(bytes.fromhex(pub.decode().strip()))

    def signed(raw):
        obj = json.loads(raw)
        check(set(obj) == {"payload", "signature"} and raw == canonical(obj) + b"\n", "noncanonical receipt")
        signature = base64.b64decode(obj["signature"], validate=True)
        check(len(signature) == 64, "signature length")
        if key:
            key.verify(signature, canonical(obj["payload"]))
        return obj["payload"]

    meta = json.loads(blobs["metadata/provenance.json"])
    manifest = blobs["original/public/freeze.json"]
    check(digest(manifest) == LOCK, "freeze digest")
    frozen = signed(manifest)
    check(frozen["files"]["public/public_ed25519.hex"]["sha256"] == PIN, "verification pin")
    check(frozen["freeze_milestones"] == [1, 3, 5, 10, 15, 20, 25, 30], "milestones")
    genesis = signed(blobs["original/public/genesis.json"])
    check(genesis["manifest"] == ref(manifest) and genesis["index"] == 0, "genesis")
    locked = [p for p in frozen["files"] if "original/" + p in blobs]
    check(len(locked) == meta["lock_entries_copied"] == 21, "freeze coverage")
    for p in locked:
        check(ref(blobs["original/" + p]) == frozen["files"][p], p)
    for p, expected in meta["routing_v2_verified_files"].items():
        check(ref(blobs["original/" + p]) == expected, p)
    sources = list(csv.DictReader(io.StringIO(blobs["original/public/sources.csv"].decode())))
    tree = [{"path": x["path"], "sha": x["git_sha1"], "size": int(x["size"])} for x in sources]
    check(len(tree) == 28 and tree == json.loads(blobs["metadata/tree.28.json"]), "public source references")
    check(frozen["archive_revision"] == blobs["metadata/commit"].decode().strip(), "upstream revision")
    allocation = json.loads(blobs["original/public/allocation.json"])
    for name, field in [("membership", "membership"), ("panel_map", "panel_map"), ("d_panel", "packet")]:
        check(frozen["private_commitments"][name + ".json"]["sha256"] == allocation[field + "_sha256"], name)
    check([allocation["flow"][s]["constructs"] for s in ("train", "dev", "test")] == [514, 258, 377], "counts")
    events = []
    last = None
    for raw in blobs["evidence/receipts.jsonl"].splitlines(keepends=True):
        event = signed(raw)
        if events:
            check(event["index"] > events[-1]["index"], "event order")
            if event["index"] == events[-1]["index"] + 1:
                check(event["previous"] == last, "consecutive event link")
        last = digest(raw[:-1])
        events.append(event)
    check(len(events) == 55 and last == meta["log_tip"] == TIP, "receipt set or final tip")

    def one(kind, **filters):
        results = [x for x in events if x["kind"] == kind and all(x.get(k) == v for k, v in filters.items())]
        check(len(results) == 1, (kind, filters))
        return results[0]

    check(one("routing_amendment")["document"] == meta["routing_v2"], "routing digest")
    direct = one("D_response")
    check(direct["valid"] and direct["received_labels"] == 0 and
          direct["artifact"] == meta["withheld_D_predictions"] and
          direct["delivered_input"] == frozen["private_commitments"]["direct_only.txt"], "direct receipt")
    milestone = blobs["evidence/milestone_10.json"]
    seal = one("milestone_sealed")
    m = signed(milestone)
    check(seal["identity"] == ref(milestone) and m["manifest"] == ref(manifest) and
          m["chain_tip"] == seal["previous"] and m["milestone"] == 10, "C10 seal")
    versions = list(csv.DictReader(io.StringIO(blobs["metadata/rounds.tsv"].decode()), delimiter="\t"))
    check(len(versions) == 13, "trajectory length")
    rows = volume = 0
    measures = ["direction", "delta_mae", "profile_mae", "profile_pearson", "mean_prediction_bias"]
    previous = frozen["files"]["public/E-author.md"]["sha256"]
    for i in range(12):
        event = one("dev", round=i)
        submission = one("submission", round=i)
        ack = one("ack", round=i)
        relayed = one("relay_prepared", round=i)
        code = blobs[f"trajectory/rule_{i:02d}.py"]
        note = blobs[f"trajectory/note_{i:02d}.txt"]
        raw = blobs[f"trajectory/dev_{i:02d}.json"]
        metrics = json.loads(raw)
        record = versions[i]
        check(ref(code) == event["source"] and ref(note) == event["note"] and
              ref(raw) == event["dev_metrics"] and event["test_calls"] == 0 and event["full_dev_calls"] == 1, i)
        check(submission["source_sha256"] == digest(code) and submission["note_sha256"] == digest(note)
              and submission["responds_to"] == previous, i)
        check(record["version"] == ("E0" if i == 0 else f"C{i}") and
              record["state"] == ("frozen_E0" if i == 0 else "frozen_E1" if i == 10 else "dev_only") and
              int(record["source_lines"]) == len(code.splitlines()) <= 240 and
              record["sha256_source"] == digest(code) and int(record["eligible_update"]) == event["candidate"]
              == (i in frozen["freeze_milestones"]), i)
        check(all(record[k] == format(metrics[k], ".5f") for k in measures), i)
        check(int(record["prior_ack_rows"]) == rows == event["previous_exposed_rows"] and
              int(record["prior_packet_bytes"]) == volume and
              ack["observed_rows"] == event["eligible_rows"] == 8 and
              event["packet"] == relayed["packet"] == {"bytes": ack["packet_bytes"], "sha256": ack["sha256"]}, i)
        if i == 10:
            check(m["confirmed_rows"] == rows == 80 and m["packet_bytes"] == volume == 17206
                  and m["source"] == ref(code) and m["note"] == ref(note) and m["dev_metrics"] == ref(raw)
                  and m["aggregates"] == {k: metrics[k] for k in measures}, "C10 checkpoint")
        rows += ack["observed_rows"]
        volume += ack["packet_bytes"]
        previous = ack["sha256"]
    rejected = one("failure")
    source = blobs["trajectory/rejected_C12/source.txt"]
    check(rejected["source"] == ref(source) and rejected["note"] == ref(blobs["trajectory/rejected_C12/note.txt"])
          and rejected["actual_lines"] == len(source.splitlines()) == 246 and rejected["maximum_lines"] == 240
          and not rejected["executed"] and rejected["full_dev_calls"] == rejected["test_calls"] == 0, "C12 failure")
    check(versions[-1]["sha256_source"] == digest(source) and versions[-1]["state"] == "rejected_before_execution"
          and all(versions[-1][k] == "NA" for k in measures) and int(versions[-1]["prior_ack_rows"]) == rows == 96
          and int(versions[-1]["prior_packet_bytes"]) == volume == 20694, "C12 exposure")
    choice = one("freeze_choice")
    check(choice["last_round"] == 11 and choice["include_E0"] and
          choice["selected"] == one("terminal_begin")["selected"] == 10 and
          rejected["index"] < choice["index"] < one("terminal_begin")["index"], "frozen choice")
    check(one("terminal_complete")["test_passes"] == 1 and
          one("terminal_complete")["aggregate"] == meta["private_terminal_aggregate"] and
          meta["private_terminal_aggregate"]["sha256"] == END, "terminal commitment")
    print(f"OK {len(blobs)} listed files, {len(locked)} original lock entries, {len(events)} selected event receipts")
    print("E0 and C10 frozen. C11 development only. C12 rejected before execution. No score recomputation.")
    print("Ed25519 signatures checked for included records." if key else "Ed25519 verification skipped. No independent public key supplied.")


if __name__ == "__main__":
    main()
