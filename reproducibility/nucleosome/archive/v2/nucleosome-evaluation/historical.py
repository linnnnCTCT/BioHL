"""Optional historical comparison, Linux x86-64. Run only with trusted pinned sources."""
from shared import W, R, PINS, read, cohort, measure, sha, dump, rc, save
from outside import short
from scipy.special import logsumexp
import numpy as np
import os
import re
import csv
import subprocess
import platform
from pathlib import Path

HIST = W/"historical"
OLD = W/"runtime/usr/lib/x86_64-linux-gnu"
DEB = W/"libstd.deb"
URL = "https://deb.debian.org/debian/pool/main/g/gcc-3.3/libstdc++5_3.3.6-34_amd64.deb"


def prepare():
    assert platform.machine()=="x86_64" and re.fullmatch("[A-Za-z0-9_./-]+",str(HIST))
    HIST.mkdir(mode=0o700)
    assert subprocess.check_output(["git","-C",W/"H","rev-parse","HEAD"],text=True).strip()==PINS["H"]
    contents = subprocess.check_output(["git","-C",W/"H","archive",PINS["H"]])
    subprocess.run(["tar","-xf","-"], input=contents, cwd=HIST, check=True)
    if not DEB.exists():
        subprocess.run(["curl","-fsSL","--retry","3",URL,"-o",DEB],check=True)
    assert sha(DEB)=="7b471eeb66000eac7cd8d9400410fb3125c05635bc19513567b7190dc099c26b"
    subprocess.run(["dpkg-deb","-x",DEB,W/"runtime"],check=True)
    subprocess.run(["make","install"],cwd=HIST,check=True,stdout=subprocess.DEVNULL)
    for sub in ["models","templates"]:
        (HIST/sub).chmod(0o700)


def official(src, dst):
    env = dict(os.environ, LD_LIBRARY_PATH=f"{HIST}/lib:{OLD}", LC_ALL="C")
    subprocess.run(["perl","nucleosome_prediction.pl","-raw_binding","-t","score",
                    "-s",src,"-p",dst,"-tab"], cwd=HIST,env=env,check=True)


def score(seqs):
    size = len(seqs[0])
    assert all(len(s)==size and set(s)<=set("ACGT") for s in seqs)
    with (HIST/"queries.fa").open("w") as f:
        for i,s in enumerate(seqs):
            f.write(f">A{i:06d}\n{s}\n>B{i:06d}\n{rc(s)}\n")
    official("queries.fa", "raw")
    values = np.full((len(seqs),2,size-146),np.nan)
    with (HIST/"raw.tab").open() as f:
        reader = csv.reader(f, delimiter="\t")
        assert next(reader) == ["Sequence","Position","Raw Binding (log ratio)"]
        for name, pos, raw in reader:
            assert re.fullmatch("[AB][0-9]{6}",name)
            assert 146<=int(pos)<size
            key = (int(name[1:]),"AB".index(name[0]),int(pos)-146)
            assert np.isnan(values[key])
            values[key] = float(raw)
    assert np.isfinite(values).all()
    return logsumexp(values,axis=(1,2))-np.log(2*(size-146))


if __name__=="__main__":
    assert read(R/"outside.json")["candidate_pairs"]==23069
    prepare()
    official("input.fa","demo")
    assert (HIST/"demo.tab").read_bytes()==(HIST/"raw_output.tab").read_bytes()
    report = dict(demo_sha256=sha(HIST/"demo.tab"),commit=PINS["H"])
    for split,seqs in [("test",[row[0] for row in cohort("test")]),
                       ("external",[row[1] for row in short()])]:
        v, cost = measure(score, seqs)
        save("Kaplan", v, split)
        report[split] = dict(rows=len(v), scores_per_row=2*(len(seqs[0])-146),
                             wall_s=cost["wall_s"])
    dump(R/"history_model.json",report)
    print(report)
