#!/usr/bin/env python3
"""Independently reconstruct the historical R1 row-membership audit.

This newly written verification utility is not the original data builder.
It does not reconstruct model windows or inference arrays.
"""
import argparse, csv, hashlib, io, math, sys
from collections import Counter
from pathlib import Path

SOURCE = "https://raw.githubusercontent.com/KosuriLab/MFASS/9a8e4f27106be52aeb11acad27f95f5cded663a8/processed_data/snv/snv_data_clean.txt"
SOURCE_SHA256 = "a637ca0e307e66ff48811ec7efa22b9ce453bc7883b04f0cacb867f7283132d8"
N = {"FIT": 13848, "DEV": 6540, "H": 7345}
HASH = {
    "FIT": "b24af0db7c9a0683b16f3cc51520aa18b49e412620dc1b8d3e84655804ef1ace",
    "DEV": "4369210c8b95e9b786cb55c576590d86b99687e5576c501efc85e24c55fd8c44",
    "H": "7a5a0f645d8a12d8b99b592cd9a1014f5499584dedc7f26d1e8dc3a3b678e8c0",
    "all": "b421f0459e9fe1fa9cd4da95851a3ff9179aa0b8b493bd80c5e88e61fa6600d4",
}
CHROM = {
    "FIT": "2 4 5 7 8 14 15 16 17 18 X Y",
    "DEV": "3 6 10 12 21 22",
    "H": "1 9 11 13 19 20",
}
SPLIT = {"chr" + c: k for k, v in CHROM.items() for c in v.split()}
CHROM_N = dict(zip(
    ["chr" + str(i) for i in range(1, 23)] + ["chrX", "chrY"],
    [2352, 2653, 1806, 790, 1199, 1273, 1582, 1449, 1415, 1166, 1508,
     1549, 157, 905, 1217, 1460, 1652, 436, 1141, 772, 229, 517, 493, 12]))
REQUIRED = {"category", "nat_v2_index", "v2_dpsi", "strong_lof", "ref_allele", "alt_allele", "chr"}

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def line_hash(lines):
    return sha("".join(f"{i}\n" for i in sorted(lines)).encode("ascii"))

def finite(x):
    try:
        f = float(x)
    except (ValueError, TypeError):
        return None
    return f if math.isfinite(f) else None

def classify(row):
    if row["category"] != "mutant":
        return None
    nat, delta = map(finite, (row["nat_v2_index"], row["v2_dpsi"]))
    if nat is None or nat < 0.5 or delta is None:
        return None
    if row["strong_lof"] not in ("TRUE", "FALSE"):
        return None
    ref, alt = row["ref_allele"].upper(), row["alt_allele"].upper()
    if ref not in {"A", "C", "G", "T"} or alt not in {"A", "C", "G", "T"} or ref == alt:
        return None
    y = int(delta <= -0.5)
    if y != int(row["strong_lof"] == "TRUE"):
        raise ValueError("Source strong_lof conflicts with measured endpoint")
    chrom = row["chr"]
    if not chrom.startswith("chr"):
        chrom = "chr" + chrom
    if chrom not in SPLIT:
        raise ValueError(f"Unknown chromosome {chrom!r}")
    return chrom, y

def reconstruct(raw):
    if sha(raw) != SOURCE_SHA256:
        raise ValueError("Source SHA-256 does not match historical audit")
    lines = raw.decode("utf-8").splitlines()
    reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
    if not REQUIRED <= set(reader.fieldnames or []):
        raise ValueError(f"Required columns missing: {REQUIRED - set(reader.fieldnames or [])}")
    rows, positive = [], 0
    for line_no, row in enumerate(reader, start=2):
        if None in row or any(v is None for v in row.values()):
            raise ValueError(f"Malformed source row {line_no}")
        parsed = classify(row)
        if parsed is None:
            continue
        chrom, y = parsed
        positive += y
        rows.append((line_no, chrom, SPLIT[chrom]))
    assert len(lines) == 32670 and len(rows) == 27733 and positive == 1050
    assert Counter(chrom for _, chrom, _ in rows) == CHROM_N
    assert Counter(split for _, _, split in rows) == N
    for k, expected in HASH.items():
        got = line_hash(line for line, _, split in rows if k == "all" or split == k)
        if got != expected:
            raise ValueError(f"{k} source-line fingerprint mismatch: {got}")
    return rows

def self_test():
    row = dict(category="mutant", nat_v2_index="0.7", v2_dpsi="-0.5",
               strong_lof="TRUE", ref_allele="A", alt_allele="T", chr="chr1")
    assert classify(row) == ("chr1", 1)
    assert classify(dict(row, v2_dpsi="NA")) is None
    assert classify(dict(row, alt_allele="AA")) is None
    assert classify(dict(row, nat_v2_index="0.499")) is None
    assert classify(dict(row, v2_dpsi="-0.49", strong_lof="FALSE")) == ("chr1", 0)
    try:
        classify(dict(row, strong_lof="FALSE"))
    except ValueError:
        pass
    else:
        raise AssertionError("Conflicting label accepted")
    assert sum(CHROM_N.values()) == 27733
    assert {k: sum(v for c, v in CHROM_N.items() if SPLIT[c] == k) for k in N} == N
    assert line_hash([7, 2]) == sha(b"2\n7\n")
    print("self-test OK; historical sample-level reconstruction not run by this test")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, help="Locally downloaded upstream clean table")
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args()
    if args.self_test:
        self_test()
        return
    if args.source is None:
        p.error(f"--source required. Download {SOURCE} and verify pinned SHA-256.")
    rows = reconstruct(args.source.read_bytes())
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["source_line", "chromosome", "split"])
    out.writerows(rows)
    print("27,733 source rows, split hashes and 1,050 positives matched historical audit.", file=sys.stderr)

if __name__ == "__main__":
    main()
