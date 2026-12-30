"""Custodian metadata audit only. Extract sequences, without scoring or parsing target numbers."""
import argparse
from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from rapidfuzz.distance.Levenshtein import distance
from rapidfuzz.process import extractOne

from evaluate import rc, sha
from prepare import require, start

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
ASSETS = {
    "npesupp.zip": (PMC + "PMC12412783.1/gkaf822_supplemental_files.zip",
                    "44f8bcc2034a1c451131ed3945d7b687ded89472c1b43a647586a3051b818491"),
    "motifPMC.xml": (PMC + "PMC2943623.1/PMC2943623.1.xml",
                     "cde984f6b7bd028548e152b7c56f06ff718664b1fa7f65efb012ffe3346d6256"),
    "schnepf.xlsx": ("https://ars.els-cdn.com/content/image/1-s2.0-S2589004220300079-mmc2.xlsx",
                     "d5f60af56b64019b792735c6b259b16152433402c7526b7a80c1f72daec90be2"),
}
PDF = "c9f8b4be5a8b254e0546f37db480b853461b1823c7157a6302b5faab9e32bc69"
DIR = Path("candidates")


def fetch():
    DIR.mkdir(exist_ok=True)
    for name, (url, expected) in ASSETS.items():
        path = DIR / name
        if not path.exists():
            tmp = path.with_suffix(".partial")
            subprocess.run(["curl", "-fsSL", "--retry", "2", "--max-time", "180",
                            url, "-o", str(tmp)], check=True)
            require(sha(tmp.read_bytes()) == expected, name)
            tmp.replace(path)
        require(sha(path.read_bytes()) == expected, name)


def chunks(s, k):
    return tuple(s[i:i+k] for i in range(len(s) - k + 1))


def chen():
    with ZipFile(DIR / "npesupp.zip") as z:
        pdf = z.read("Final resubmission for supplementary information.pdf")
    require(sha(pdf) == PDF, "Chen supplement")
    page = subprocess.check_output(
        ["pdftotext", "-layout", "-f", "14", "-l", "14", "-", "-"], input=pdf).decode()
    require("Table S1. NPE sequences (247bp)" in page, "S1 layout")
    lines = [line.strip() for line in page.splitlines()
             if re.fullmatch(r"(?:YNN[1-7]\s+)?[ACGT]{5,}", line.strip())]
    require(len(lines) == 35, "S1 lines")
    result = {}
    for k in range(7):
        group = lines[5*k:5*k+5]
        name = f"YNN{k+1}"
        require(group[2].split()[0] == name, "S1 name")
        dna = "".join(x.split()[-1] for x in group)
        require(len(dna) == 247, "S1 length")
        result[name] = chunks(dna, 147)
    require(len({min(v[0] + v[-1][47:], rc(v[0] + v[-1][47:]))
                 for v in result.values()}) == 7, "S1 duplicate")
    return result


def takasuka():
    doc = ET.parse(DIR / "motifPMC.xml")
    table = doc.find(".//table-wrap[@id='T1']")
    rows = list(table.iter("tr"))
    text = lambda cell: "".join(cell.itertext()).strip()
    require(len(rows) == 38 and "20 bp" in text(rows[0][1])
            and "Fold out-competition" in text(rows[0][2])
            and text(rows[1][0]).startswith("601"), "T1 layout")
    result, seen = {}, set()
    for k in range(1, 19):
        top, bottom = rows[2*k:2*k+2]
        name = text(top[0])
        require(name.startswith(f"{k}. ") and not text(bottom[0]), "T1 row order")
        if k in {14, 15}:
            require("(mix)" in name, "T1 mixture")
            continue
        match = re.fullmatch("5′ ([ACGT]{20}) 3′", text(top[1]))
        require(match is not None, "T1 forward")
        unit = match[1]
        require(text(bottom[1]) == f"3′ {rc(unit)[::-1]} 5′", "T1 opposite strand")
        key = min(s[i:] + s[:i] for s in (unit, rc(unit)) for i in range(20))
        require(key not in seen, "T1 duplicate")
        seen.add(key)
        result[str(k)] = chunks(unit * 10, 147)[:20]
    require(len(result) == 16, "T1 size")
    return result


def schnepf():
    # Resolve B and E only, using the original worksheet names and ordering.
    with ZipFile(DIR / "schnepf.xlsx") as z:
        shared = ["".join(t.text for t in v.findall(".//{*}t"))
                  for v in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")

    def field(r, col):
        cell = r.find(f"{{*}}c[@r='{col}{r.get('r')}']")
        v = cell.find("{*}v").text
        return shared[int(v)] if cell.get("t") == "s" else v

    require([field(rows[0], k) for k in "BCE"] == ["Name", "ddG", "sequence"], "Data S1 header")
    source = sorted((field(r, "B"), field(r, "E").upper()) for r in rows[1:])
    require(len(source) == len(dict(source)) == 47, "Data S1 identity")
    require(all(len(s) >= 147 and set(s) <= set("ACGT") for _, s in source), "Data S1 bases")
    short = {k: s for k, s in source if len(s) == 147}
    require(len(short) == 37 and sum(k.startswith("Dmel") for k in short) == 29
            and "601_dpl" in short, "Data S1 subsets")
    return dict(source)


def words(seqs):
    return {min(w, rc(w)) for s in seqs for w in chunks(s, 40)}


def near(query, targets):
    # Direct both-strand cutoff search, independent of seed filtering.
    return any(extractOne(z, targets, scorer=distance, score_cutoff=15) is not None
               for s in sorted(set(query)) for z in (s, rc(s)))


def conflict(a, b):
    return bool(words(a) & words(b)) or near(a, b)


def components(cohort):
    parent = {k: k for k in cohort}
    for i, j in combinations(cohort, 2):
        if parent[i] != parent[j] and conflict(cohort[i], cohort[j]):
            old = parent[j]
            for k in parent:
                if parent[k] == old:
                    parent[k] = parent[i]
    return len(set(parent.values()))


def digest(cohort):
    return sha("".join(f"{k}\t{s}\n" for k, seqs in cohort.items() for s in seqs).encode("ascii"))


def screen(cohorts, kaplan, previous):
    ref = {"Kaplan": kaplan, "Schnepf": [v for s in previous.values() for v in chunks(s, 147)]}
    matches = defaultdict(set)
    index = defaultdict(set)
    for name, cohort in cohorts.items():
        for key, seqs in cohort.items():
            for w in words(seqs):
                index[w].add((name, key))
    for source, targets in ref.items():
        for t in targets:
            for w in words((t,)):
                for name, key in index.get(w, ()):
                    matches[name, source, "shared40"].add(key)
        for name, cohort in cohorts.items():
            for key, seqs in cohort.items():
                if near(seqs, targets):
                    matches[name, source, "edit_le15"].add(key)
    for a, b in combinations(cohorts, 2):
        for i, j in product(cohorts[a], cohorts[b]):
            if conflict(cohorts[a][i], cohorts[b][j]):
                matches[a, b, "any"].add(i)
                matches[b, a, "any"].add(j)
    clean, audit = {}, {}
    for name, cohort in cohorts.items():
        excluded = set().union(*(v for k, v in matches.items() if k[0] == name))
        expected = {"2", "3", "4"} if name == "Takasuka" else set()
        require(excluded == expected, "pre-registered overlap check failed")
        keep = clean[name] = {k: v for k, v in cohort.items() if k not in excluded}
        audit[name] = dict(eligible=len(cohort), kept=len(keep), groups=components(keep),
                           excluded=len(excluded), input_sha256=digest(keep),
                           windows=sum(map(len, keep.values())),
                           overlap={s: {m: len(matches[name, s, m])
                                        for m in ("shared40", "edit_le15")} for s in ref},
                           cross_new_sources=sum(len(matches[name, o, "any"])
                                                 for o in cohorts if o != name))
    return clean, audit


def run():
    import data
    data.fetch()
    fetch()
    kaplan = [r["SEQUENCE"] for r in data.supplement("annot.gz")]
    require(len(kaplan) == 26620 and all(len(s) == 150 and set(s) <= set("ACGT")
                                         for s in kaplan), "GEO annotation")
    previous = schnepf()
    short = {k: (s,) for k, s in previous.items() if len(s) == 147}
    external_words = words(previous.values())
    require(not any(words([s]) & external_words for s in kaplan), "prior shared 40-mer")
    require(not near([v[0] for v in short.values()], kaplan), "prior near duplicate")
    _, audit = screen({"Chen": chen(), "Takasuka": takasuka()}, kaplan, previous)
    return dict(assets=ASSETS, chen_pdf_sha256=PDF, kaplan_rows=len(kaplan),
                schnepf=dict(checked=len(previous), native_147=len(short),
                             input_sha256=digest(short), shared40_with_kaplan=0,
                             native_147_edit_le15_to_kaplan=0), exploratory=audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_dir", type=Path)
    start(parser.parse_args().private_dir)
    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
