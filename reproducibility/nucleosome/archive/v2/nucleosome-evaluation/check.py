"""Reconcile the S command-line release and independent calculations with public results."""
from shared import ROOT,W,S,R,read,sha,dump
from pin import verify
import numpy as np


def compare(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        return max([compare(x[k],y[k]) for k in x] or [0.])
    if isinstance(x,(int,float)):
        assert abs(x-y)<1e-10
        return abs(x-y)
    assert x==y
    return 0.


def check():
    snap = verify()
    fitted = read(S/"local/development.json")
    original = read(S/"results/development.json")
    assert len(fitted)==len(original)==33
    counts = {k:sum(r[k]==original[t][k] for t,r in fitted.items())
              for k in ["dev_sha256","state_sha256"]}
    assert min(counts.values())==33
    matrix = np.column_stack([np.load(W/"pred/test"/(name+".npy")) for name in snap["stage1"]])
    np.testing.assert_array_equal(matrix,np.load(S/"local/joint_predictions.npy"))
    legacy = read(S/"results/test.json")
    local = read(S/"local/test_result.json")
    assert all(local[k]==legacy[k] for k in ["predictions_sha256","labels_sha256"])
    stats = dict(stage1_exact_matches=counts,joint_prediction_and_target_match=True,
                 independent=read(S/"local/independent.json"))
    reports = read(R/"outcomes.json")
    for dataset,out in reports.items():
        for model,row in out["models"].items():
            for k,v in row.items():
                if k.endswith("_ci"):
                    assert v["invalid"]==0, (dataset,model,k)
    dump(R/"checks.json",stats)
    for file in ["outcomes.json","checks.json","coverage.json"]:
        path = ROOT/"results"/file
        if path.exists():
            print(file, "max absolute difference",compare(read(path),read(R/file)))
    print("All stored states, stage-one predictions and sampled endpoints verified.")


if __name__=="__main__":
    check()
