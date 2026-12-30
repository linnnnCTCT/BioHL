#!/usr/bin/env python3
"""Verify recovered file integrity and gzip-form originals; no new model scoring."""
from pathlib import Path
import csv,gzip,hashlib,io
root=Path(__file__).resolve().parent
with (root/"RECOVERED.tsv").open(newline="",encoding="utf-8") as f: rows=list(csv.DictReader(f,delimiter="\t"))
for r in rows:
 p=root/r["path"];b=p.read_bytes()
 assert hashlib.sha256(b).hexdigest()==r["stored_sha256"],p
 if r["form"]=="gzip":
  raw=gzip.decompress(b)
  assert hashlib.sha256(raw).hexdigest()==r["original_sha256"],p
  if p.name.endswith("pred.csv.gz"):
   q=csv.DictReader(io.StringIO(raw.decode()))
   v=list(q); assert q.fieldnames==["id","ddg"] and len(v)==27328 and len({x["id"] for x in v})==27328,p
 elif r["form"]=="original":
  assert hashlib.sha256(b).hexdigest()==r["original_sha256"],p
print(f"Verified {len(rows)} recovered artifacts; no prediction regeneration.")
