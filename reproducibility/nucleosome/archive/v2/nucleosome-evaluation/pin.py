"""Bind code, decisions, cohort definitions and digests of unpublished predictions."""
from shared import ROOT, W, R, S, A, B, PINS, read, sha, dump
import numpy as np
import sys

CODE = ["shared.py","ledger.py","predict.py","comparators.py","historical.py","outside.py",
        "PROTOCOL.md","requirements.txt","pin.py"]
FIXED = ["A30b","A_00c","A_00d","B_ref","Kaplan","gc2","no_direction","no_residual_forests"]


def freeze():
    selected = {key: read(R/f"{key}.json")["selected"] for key in "PF"}
    reports = ["P","F","stage1","audit","advanced","reference","history_model","transfer","outside"]
    for name in reports:
        assert (R/f"{name}.json").is_file()
    assert read(R/"advanced.json")["A30b"]["147_rejected"]=="Expect 150 nt"
    assert read(R/"audit.json")["near_duplicate_pairs"]==0
    assert read(R/"outside.json")["full_edit_le15"]==0
    stage1 = read(S/"results/freeze.json")["contestants"]
    wanted = dict(test=stage1+FIXED+[m for g in selected.values() for m in g.values()],
                  external=["gc","gc2","freq3","Kaplan"])
    hashes = {}
    for split, models in wanted.items():
        source = W/"pred"/split
        assert sorted(p.stem for p in source.glob("*.npy")) == sorted(models)
        hashes[split] = {}
        for m in models:
            path = source/f"{m}.npy"
            p = np.load(path, allow_pickle=False)
            assert p.shape == ((2407,) if split=="test" else (37,))
            assert np.isfinite(p).all() and np.ptp(p)>0
            hashes[split][m] = sha(path)
    return dict(inputs=PINS, decision="A30b",selected=selected, stage1=stage1,
                sha256={p:sha(ROOT/p) for p in CODE},
                audit_sha256={p:sha(R/p) for p in ["audit.json","trajectory.csv","outside.json"]},
                predictions_sha256=hashes)


def verify():
    snap = freeze()
    assert snap == read(ROOT/"release.lock.json"), "Prediction or code mismatch, stop before outcomes"
    return snap


if __name__=="__main__":
    if sys.argv[1:]==["--initial"]:
        assert not (ROOT/"release.lock.json").exists()
        dump(ROOT/"release.lock.json",freeze())
    else:
        verify()
    print("Predictions locked on yeast and 147 nt controls")
