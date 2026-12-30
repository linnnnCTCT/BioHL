#!/usr/bin/env python3
"""Check recovered Q17 aggregate receipt hashes and internal tables, not individual forecasts or signatures."""
from pathlib import Path
import csv, hashlib, io, json, math
def verify(read):
    receipt=json.loads(read("receipt.json"))["payload"]
    for name,v in receipt["files"].items():
        b=read(name)
        assert len(b)==v["bytes"] and hashlib.sha256(b).hexdigest()==v["sha256"],name
    report=json.loads(read("terminal_result.json"))["payload"]
    def table(n):return list(csv.DictReader(io.StringIO(read(n).decode()),delimiter="\t"))
    def equal(s,x):
        if x is None:return s in ("","None")
        return math.isclose(float(s),float(x),rel_tol=1e-12,abs_tol=1e-14)
    seen=set()
    for r in table("metrics.tsv"):
        key=(r["split"],r["model"]); assert key not in seen;seen.add(key)
        m=report[key[0]]["metrics"][key[1]]
        for k,v in r.items():
            if k not in ("split","model"): assert equal(v,m[k]),(key,k)
    assert seen=={(k,m) for k in ("dev","test","panel") for m in report[k]["metrics"]}
    for r in table("paired_advantages.tsv"):
        m=report[r["split"]]["paired_advantages"][r["comparison"]][r["metric"]]
        for k in ("advantage","blocks_favor","loo_max","loo_min"):assert equal(r[k],m[k]),(r,k)
    selected=[r["version"] for r in table("dev_history.tsv") if r["terminal_included"]=="True"]
    assert selected==["E0","C10"] and report["accounting"]["selection"]["selected"]==10 and receipt["selected"]=="C10"
    print("PASS: 5 original receipt members, aggregate metrics/paired tables, historical C10 selection. No individual prediction or signature verification.")
if __name__=="__main__":
    root=Path(__file__).resolve().parent/"audit"
    verify(lambda name:(root/name).read_bytes())
