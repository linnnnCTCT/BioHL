#!/usr/bin/env python3
"""Verify archived original files without training, data access or score regeneration."""
from pathlib import Path
import csv, hashlib
root = Path(__file__).resolve().parent
with (root / "MANIFEST.tsv").open(newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
for row in rows:
    p = root / row["path"]
    b = p.read_bytes()
    h = hashlib.sha1(b"blob " + str(len(b)).encode() + b"\0" + b).hexdigest()
    assert h == row["git_blob_sha1"], p
    assert len(b) == int(row["bytes"]), p
    if row["sha256"]:
        assert hashlib.sha256(b).hexdigest() == row["sha256"], p
print(f"Verified {len(rows)} original archived files; no prediction regeneration.")
