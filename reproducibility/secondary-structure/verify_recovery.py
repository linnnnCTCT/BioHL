"""Offline recovery check. Never imports experiment code or opens individual observations."""
import argparse
import ast
import base64
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parent
ARCHIVES = {
    "e88782a7f4473675efa7ece2d3965ad14f53c94550c205b50b9c35cf2cf31a4e": "release.json",
    "91820d3578176fbc078c8fc94c16369871cccde7edd8e2e50f7b7ecef66de568": "manifest.json",
}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical(obj):
    return (json.dumps(obj, sort_keys=True, ensure_ascii=True, separators=(",", ":")) + "\n").encode()


def read(name):
    path = ROOT / name
    require(path.is_file() and not path.is_symlink() and ROOT in path.resolve().parents, name)
    return path.read_bytes()


def record(name):
    return json.loads(read("evidence/" + name + ".json"))


def inventory():
    hashes = {}
    for line in read("SHA256SUMS").decode("utf-8").splitlines():
        want, name = line.split("  ", 1)
        require(name not in hashes and name != "SHA256SUMS", name)
        require(digest(read(name)) == want, name)
        hashes[name] = want
        if name.endswith((".py", ".py.txt")):
            ast.parse(read(name), filename=name)
    original = record("original-files")["artifacts"]
    require(len(original) == 22, "original inventory")
    for name, info in original.items():
        require(hashes[name] == info["sha256"] and len(read(name)) == info["bytes"], name)
    release = record("release")
    for name, sha in release["source_commitments"].items():
        if "original/" + name in hashes:
            require(hashes["original/" + name] == sha, name)
    for name, sha in record("freeze")["code"].items():
        require(hashes["original/" + name] == sha, name)
    for suffix, expected in [
        ("source", record("selection")["evaluator"]),
        ("audit", record("manifest")["files"]["verify_final.py"]["sha256"]),
    ]:
        ranges = json.loads(read("evaluation/" + suffix + "-ranges.json"))
        require(ranges["sha256"] == expected, suffix)
        for name, section in ranges["excerpts"].items():
            path = "evaluation/" + name + ".py.txt"
            require(hashes[path] == section["sha256"], path)
            require(len(read(path).splitlines()) == section["last"] - section["first"] + 1, path)
    return hashes


def receipts(archive, release, hashes):
    meta = record("signatures")
    items = meta["files"]
    require(len(items) == 13, "receipt count")
    public = None
    if archive or release:
        from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
        if release:
            raw = release.read_bytes()
            require(digest(raw) == "2e332920e0cbd35670bab928cc3a924cccd97c281f14b833496cad2e807d7e1d",
                    "Unrecognized pre-dispatch release")
            public = json.loads(raw)["public"]
        else:
            raw = archive.read_bytes()
            pin = ARCHIVES.get(digest(raw))
            require(pin is not None, "Unrecognized audit archive")
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                public = json.loads(z.read(pin))["public"]
                for name, item in items.items():
                    if name in z.namelist():
                        require(digest(z.read(name)) == item["envelope_sha256"], name)
        key = bytes.fromhex(public)
        require(digest(key) == meta["issuer_public_sha256"], "issuer fingerprint")
        verifier = Ed25519PublicKey.from_public_bytes(key)
    envelopes = {}
    for name, item in items.items():
        body = read("evidence/" + name)
        require(body == canonical(json.loads(body)) and digest(body) == item["body_sha256"], name)
        sig = base64.b64decode(item["signature_base64"], validate=True)
        require(len(sig) == 64, name)
        if public:
            verifier.verify(sig, body)
            raw = canonical(dict(body=json.loads(body), public=public, sig=item["signature_base64"]))
            require(digest(raw) == item["envelope_sha256"], name)
        envelopes[name] = item["envelope_sha256"]
    for section in ("release", "manifest"):
        for name, info in record(section)["files"].items():
            if name in envelopes:
                require(info["sha256"] == envelopes[name], name)
            for folder in ("original/", "prompts/", "evidence/"):
                if name not in envelopes and folder + name in hashes:
                    require(info["sha256"] == hashes[folder + name], name)
    return envelopes


def locks(hashes, env):
    links = {
        "gold-lock": {"source": "freeze"},
        "cross-lock": {"previous": "gold-lock", "cohort": "freeze"},
        "background-lock": {"cohort": "freeze"},
        "baseline-lock": {"source": "cross-lock"},
        "M15": {"cohort": "freeze"},
        "selection": {"cohort": "freeze", "release": "release", "gold_lock": "gold-lock",
                      "milestone": "M15", "baseline": "baseline-lock", "stop_record": "stop"},
        "attempt": {"locked": "selection"},
        "forecasts-commitment": {"selection": "selection"},
        "HL-Q3-V14-aggregate": {"selection": "selection", "attempt": "attempt",
                                "forecast_lock": "forecasts-commitment"},
    }
    for section, fields in links.items():
        for field, target in fields.items():
            require(record(section)[field] == env[target + ".json"], section + "/" + field)
    b, s = record("baseline-lock"), record("selection")
    require(s["scoring"] == hashes["original/score.py"], "scorer")
    require(record("gold-lock")["implementation"] == hashes["original/gold.py"], "annotation")
    require(s["panel_commitment"] == record("freeze")["inputs_sha256"], "panel")
    require(s["E1"] == 15 and s["locked_before_test_scoring"], "final milestone")
    require(not record("attempt")["retry_allowed"], "one evaluation")
    rules = record("stop")["rules"]
    for key, path in [("preregistration", "original/PREREG.md"), ("handoff", "prompts/handoff.md"),
                      ("transport", "prompts/E-private.md")]:
        require(rules[key] == hashes[path], key)
    require(b["script"] == hashes["original/baselines.py"], "baseline implementation")
    require((b["n"], b["sites"], b["dev_accessed_for_fit"], b["test_accessed_for_fit"],
             b["external_weights"]) == (80, 19668, 0, 0, 0), "fit scope")
    path = "weights/train-weights.npz"
    require(b["model"] == hashes[path], path)
    expected = {"cnt", "prior", "info", "W", "b"}
    expected.update(f"net_{k}_{j}" for k in range(3) for j in range(12))
    with zipfile.ZipFile(io.BytesIO(read(path))) as z:
        require(len(z.namelist()) == 41 and set(z.namelist()) == {k + ".npy" for k in expected}, path)
        require(z.testzip() is None, "array archive CRC")


def trace():
    agg, m, stop = record("HL-Q3-V14-aggregate"), record("M15"), record("stop")
    rows = list(csv.DictReader(io.StringIO(read("trajectory/rounds.csv").decode("utf-8"))))
    packets = json.loads(read("trajectory/dev-feedback.json"))
    require(len(rows) == len(packets) == len(m["commitments"]) == 16, "trace length")
    require(len(agg["dev_checks"]) == 15 and agg["exposure"] == stop, "feedback history")
    require(agg["e1_stage"] == m["latest_completed_milestone"] == 15, "stage")
    for i, (row, pkt, link) in enumerate(zip(rows, packets, m["commitments"])):
        require(i == int(row["stage"]) == pkt["stage"] == link["stage"] == pkt["packet"] - 1, "order")
        require(row["admission_sha256"] == link["admission"], "admission")
        require(pkt["receipt"] == ("signed return" if i < 15 else "unconfirmed"), "delivery")
        require(pkt["independent_view_count"] is None and pkt["self_reported_cases_viewed"] == 0, "view")
        dev = pkt["aggregates"]
        require(len(canonical(dev)) == pkt["aggregate_json_bytes"], "feedback bytes")
        require(dev["protein_q3"] == float(row["dev_protein_q3"]), "DEV Q3")
        require(dev["protein_f1"] == float(row["dev_protein_macro_f1"]), "DEV F1")
        require(sum(map(sum, dev["confusion_HEC_by_HEC_invalid"])) == 6169, "DEV size")
        if i:
            check = agg["dev_checks"][i - 1]
            require(i == check["round"], "round")
            for field in ("target", "direction", "supported", "prior", "current"):
                require(row[field] == str(check[field]), field)
    for point in m["completed"]:
        r = rows[point["stage"]]
        require(r["dev_receipt_sha256"] == point["result"], "milestone receipt")
        require(float(r["dev_protein_q3"]) == point["protein_q3"], "milestone Q3")
        require(float(r["dev_protein_macro_f1"]) == point["protein_f1"], "milestone F1")
    for method, v in record("selection")["versions"].items():
        r = rows[v["stage"]]
        require(v["program"] == r["code_sha256"] and v["bytes"] == int(r["code_bytes"]), method)
        require(v["dev_receipt"] == r["dev_receipt_sha256"], method)
    confirmed = stop["confirmed_1_to_15"]["available"]
    for name, key in [("counterexamples_available", "examples"), ("context_residues_available", "context_residues"),
                      ("aggregate_json_bytes", "aggregate_bytes"), ("example_json_bytes", "example_bytes")]:
        require(sum(p[name] for p in packets[:15]) == confirmed[key], name)
    require(stop["c16"]["receipt"] == "unconfirmed" and stop["author_iterations_ended"], "stop")
    for method, scopes in agg["scores"].items():
        require(set(scopes) == ({"panel"} if method == "D" else {"panel", "dev", "test"}), method)
        for scope, result in scopes.items():
            counts = record("freeze")["counts"][scope]
            require((result["chains"], result["groups"], result["n"]) ==
                    (counts["chains"], counts["groups"], counts["scorable"]), scope)
            require(all(g["groups"] >= 3 for g in result.get("strata", {}).values()), "suppression")
    require(len(agg["comparisons"]) == 18 and sum(map(len, agg["comparisons"].values())) == 29, "pairs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--audit-release", type=Path, help="original signed release envelope")
    group.add_argument("--audit-zip", type=Path, help="original pre-dispatch or final aggregate ZIP")
    args = parser.parse_args()
    hashes = inventory()
    envelopes = receipts(args.audit_zip, args.audit_release, hashes)
    locks(hashes, envelopes)
    trace()
    print(f"OK: {len(hashes)} files, 22 originals, 13 receipt bodies, 41 weight arrays, stages 0 to 15.")
    print("All 13 Ed25519 signatures verified." if args.audit_zip or args.audit_release else
          "Signatures unchecked. Supply --audit-release or --audit-zip to verify signatures.")
    print("No training, individual data access, prediction or scoring.")
