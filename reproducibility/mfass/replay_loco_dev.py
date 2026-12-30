#!/usr/bin/env python3
"""Independent recovery replay of historical R1 DEVELOPMENT scores only.

Requires authorized original FIT.npz/DEV.npz and the pinned public MFASS table.
No H/test data are used. No fitting option or candidate choice is exposed.
The output contains public assay IDs, source-line numbers and model scores;
it never releases sequences or assay labels. The historical strict R1 decision
is not modified by a successful run here.
"""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[name]="1"
import argparse, csv, hashlib, importlib.util, math, pathlib, sys
import numpy as np
from sklearn.metrics import average_precision_score
from verify_loco_membership import reconstruct, SPLIT, sha

KIT_SHA = {"FIT":"a17998527b6de7372fde9c7d1bd28cc9fb3df3cc68e2afac896e2839573e44d5",
           "DEV":"7e805918efae3a5e88fad00bcdcb9d5c0faf7ac6a2e9bca6709669e8b22a9a41"}
EXPECTED = {"A26":(0.32355945931432056,"bdead5c29154d58efd56efed3cab9952a3a82247f3b5be9b5491c9aa9f13c111"),
            "B30":(0.25947184591855077,"999f565cb4c49b2f3e84f68c5170cd73c9bc3b87670c875a5e66ff304e8e9c3c")}
SEED=261100241
def key(prefix,value):return hashlib.sha256((prefix+str(value)).encode("ascii")).digest()
def load_kit(root,split):
    p=root/(split+".npz")
    if sha(p.read_bytes())!=KIT_SHA[split]:raise ValueError(f"{split}: kit digest mismatch")
    with np.load(p,allow_pickle=False) as z: return {k:z[k] for k in z.files}
def record_map(source):
    raw=source.read_bytes()
    membership=reconstruct(raw)
    member={n:(c,s) for n,c,s in membership}
    result={"FIT":[],"DEV":[]}
    for n,r in enumerate(csv.DictReader(raw.decode("utf-8").splitlines(),delimiter="\t",quoting=csv.QUOTE_NONE),2):
        if n not in member:continue
        c,s=member[n]
        if s in result:result[s].append((n,r))
    for s in result:result[s].sort(key=lambda x:key("MFASS-LOCO-R1/order/",x[0]))
    return result
def verify_map(rows,kit):
    chroms=sorted([c for c,s in SPLIT.items() if s!="H"],key=lambda c:key("MFASS-LOCO-R1/block/",c))+sorted([c for c,s in SPLIT.items() if s=="H"],key=lambda c:key("MFASS-LOCO-R1/block/",c))
    blocks={c:i for i,c in enumerate(chroms)}
    trans=str.maketrans("ACGT","TGCA"); dna=np.frombuffer(b"ACGT",dtype=np.uint8)
    assert len(rows)==len(kit["y"]) and len({r["id"] for _,r in rows})==len(rows)
    for i,(line,r) in enumerate(rows):
        nat=r["nat_seq"]
        if r["strand"]=="-":nat=nat.translate(trans)[::-1]
        start=2997+int(r["start"])-int(r["snp_position"])
        assert (kit["y"][i]==int(r["strong_lof"]=="TRUE") and
                kit["alt"][i]=="ACGT".index(r["alt_allele"]) and
                kit["ref"][i,2997]=="ACGT".index(r["ref_allele"]) and
                kit["block"][i]==blocks[r["chr"]] and
                bytes(dna[kit["ref"][i,start:start+len(nat)]]).decode()==nat),f"source-line mapping mismatch: {line}"
def score_entry(model,identity,fit,dev):
    spec=importlib.util.spec_from_file_location(identity,model)
    entry=importlib.util.module_from_spec(spec);spec.loader.exec_module(entry)
    state=entry.fit(fit["ref"],fit["alt"],fit["y"],fit["block"],SEED)
    left=entry.score(state,dev["ref"],dev["alt"],2997)
    right=entry.score(state,3-dev["ref"][:,::-1],3-dev["alt"],2996)
    scores=(left+right)/2.
    assert scores.shape==(len(dev["y"]),) and np.isfinite(scores).all()
    ap=float(average_precision_score(dev["y"],scores,pos_label=1))
    digest=sha(scores.astype("<f8").tobytes())
    print(f"{identity} n={len(scores)} AP={ap:.17g} score_sha256={digest}",file=sys.stderr)
    if (ap,digest)!=EXPECTED[identity]:
        raise ValueError("Strict DEV replay mismatch; no public output written. This does not change the historical R1 gate.")
    return scores
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=pathlib.Path,required=True)
    p.add_argument("--kit",type=pathlib.Path,required=True,help="Authorized original R1 FIT.npz and DEV.npz directory")
    p.add_argument("--output",type=pathlib.Path,required=True)
    p.add_argument("--model-root",type=pathlib.Path,default=pathlib.Path(__file__).resolve().parent/"recovered/loco/frozen")
    a=p.parse_args()
    fit=load_kit(a.kit,"FIT"); dev=load_kit(a.kit,"DEV"); rows=record_map(a.source)
    verify_map(rows["FIT"],fit);verify_map(rows["DEV"],dev)
    print("Verified every source-row mapping (public ID, WT context, observed ref/alt, label and anonymous chromosome block)",file=sys.stderr)
    A=score_entry(a.model_root/"A26"/"entry.py","A26",fit,dev)
    B=score_entry(a.model_root/"B30"/"entry.py","B30",fit,dev)
    with a.output.open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(["id","source_line","score_A26","score_B30"])
        for i,(n,r) in enumerate(rows["DEV"]):w.writerow([r["id"],n,format(A[i],".17g"),format(B[i],".17g")])
if __name__=="__main__":main()
