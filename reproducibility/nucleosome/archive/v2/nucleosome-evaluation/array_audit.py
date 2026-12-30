"""Post-readout identity and direction check only. Does not change the locked target."""
import csv
import gzip
import subprocess
import numpy as np
from shared import S,W,R,dump,sha,cohort,use,read
from pin import verify

URL = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM343nnn/GSM343273/suppl/GSM343273.txt.gz"
DIGEST = "210c2a195a9f44f1b2c73790dc25c1c9fd5e806a78d431fedfc5bb291f105348"


def check():
    verify()
    assert read(R/"coverage.json")["array"]["finite_uids"]==2412
    use(S)
    import data
    path = W/"array.txt.gz"
    if not path.exists():
        subprocess.run(["curl","-fsSL","--retry","3",URL,"-o",path],check=True)
    assert sha(path)==DIGEST
    wanted = {u:s for s,_,_,ids in cohort("test") for u in ids.split(",")}
    spots = {r["ProbeUID"]:r for r in data.soft("GPL7641") if r["ProbeUID"] in wanted}
    lookup = {r["ID"]:k for k,r in spots.items()}
    ratios = {lookup[r["ID_REF"]]:float(r["VALUE"]) for r in data.soft("GSM343273")
              if r["ID_REF"] in lookup}
    assert len(ratios)==len(spots)==len(wanted)==2412
    errors = {}
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.startswith("FEATURES\t"):
                break
        cols = line.strip().split("\t")
        for r in csv.DictReader(f,fieldnames=cols,delimiter="\t"):
            uid = r["ProbeUID"]
            if uid not in wanted:
                continue
            assert uid not in errors
            m = spots[uid]
            for a,b in [("FeatureNum","ID"),("Row","Row"),("Col","Col"),
                        ("ProbeName","ProbeName"),("Sequence","SEQUENCE")]:
                assert r[a]==m[b]
            assert len(r["Sequence"])==60
            red,green = float(r["rProcessedSignal"]),float(r["gProcessedSignal"])
            assert red>0 and green>0
            errors[uid] = abs(ratios[uid]-np.log2(red/green))
    assert errors.keys()==wanted.keys() and max(errors.values())<1e-8
    summary = dict(input_sha256=DIGEST,uid_and_probe_matches=len(errors),
                   max_abs_difference_log2_red_over_green=float(max(errors.values())))
    dump(R/"array_check.json",summary)
    print(summary)


if __name__=="__main__":
    check()
