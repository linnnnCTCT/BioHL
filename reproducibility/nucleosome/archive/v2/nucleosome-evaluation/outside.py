"""Sequence-only transport checks. The measurement reader is in readout.py."""
from shared import R, S, W, XLSX, dump, rc, sha, use
from collections import Counter, defaultdict
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from rapidfuzz.distance import Levenshtein


def metadata():
    assert sha(W/"S1.xlsx") == XLSX
    with ZipFile(W/"S1.xlsx") as z:
        shared = ["".join(t.text for t in v.findall(".//{*}t"))
                  for v in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
    assert len(rows) == 48
    def field(row, col):
        cell = row.find(f"{{*}}c[@r='{col}{row.get('r')}']")
        v = cell.find("{*}v").text
        return shared[int(v)] if cell.get("t") == "s" else v
    assert [field(rows[0], k) for k in "BCE"] == ["Name", "ddG", "sequence"]
    # Never dereference C/D/F in the data rows here. Sort by name only.
    meta = sorted((field(r,"B"), field(r,"E").upper(), int(r.get("r"))) for r in rows[1:])
    assert len(set(v[0] for v in meta)) == 47
    assert all(set(s) <= set("ACGT") for _,s,_ in meta)
    return meta


def short():
    return [t for t in metadata() if len(t[1]) == 147]


def subsets(rows):
    return {
        "natural29": [i for i,(name,*_) in enumerate(rows) if name.startswith("Dmel")],
        "all37": list(range(len(rows))),
        "without601": [i for i,(name,*_) in enumerate(rows) if name != "601_dpl"],
    }


def words(s, k):
    return {min(w, rc(w)) for j in range(len(s)-k+1) for w in [s[j:j+k]]}


def groups(seqs):
    owners = {}
    ids = list(range(len(seqs)))
    for i, s in enumerate(seqs):
        for word in words(s,40):
            j = owners.setdefault(word,i)
            if ids[i] != ids[j]:
                a,b = sorted([ids[i],ids[j]])
                ids = [a if v == b else v for v in ids]
    return ids


def screen():
    use(S)
    import data
    assert sha(data.RAW/"annot.gz") == data.FILES["annot.gz"][1]
    rows, small = metadata(), short()
    ids = subsets(small)
    assert list(map(len, ids.values())) == [29,37,36]
    assert sum(name.startswith("Synt") for name,_,_ in small) == 7
    longs = [len(s) for _,s,_ in rows if len(s)!=147]
    assert len(longs)==10 and min(longs)==187 and max(longs)==300
    long_words = set().union(*(words(s,40) for _,s,_ in rows))
    seeds = defaultdict(set)
    for i,(_,s,_) in enumerate(small):
        for j in range(0,144,9):
            w = s[j:j+9]
            seeds[min(w,rc(w))].add(i)
    pairs = matches = long_hits = checked = 0
    for r in data.supplement("annot.gz"):
        s = r["SEQUENCE"]
        assert len(s)==150 and set(s) <= set("ACGT")
        checked += 1
        long_hits += bool(long_words.intersection(words(s,40)))
        # At most 15 edits cannot interrupt all 16 disjoint seeds.
        candidates = set().union(*(seeds.get(w,()) for w in words(s,9)))
        pairs += len(candidates)
        for i in candidates:
            t = small[i][1]
            matches += min(Levenshtein.distance(t,s),Levenshtein.distance(t,rc(s))) <= 15
    summary = dict(workbook_sha256=XLSX, annotation_sha256=sha(data.RAW/"annot.gz"),
                   lengths=dict(Counter(len(s) for _,s,_ in rows)),
                   annotation_rows=checked, any_shared40_rows=long_hits,
                   candidate_pairs=pairs, full_edit_le15=matches, grouping={})
    for key,idx in ids.items():
        gg = groups([small[i][1] for i in idx])
        summary["grouping"][key] = dict(n=len(gg), groups=len(set(gg)),
            size_histogram=dict(Counter(Counter(gg).values())))
    dump(R/"outside.json", summary)
    assert (checked, long_hits, pairs, matches) == (26620, 0, 23069, 0)
    print(summary)


if __name__ == "__main__":
    screen()
