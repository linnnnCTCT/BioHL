"""Read outcomes only after reproducing the immutable prediction manifest."""
from shared import S,W,R,dump,read,table,use,cohort,sha
from outside import groups, short, subsets
from paired import assess, ci
from pin import verify

from collections import Counter
import gzip
import statistics
import numpy as np
from openpyxl import load_workbook


def load_predictions(lock, split):
    out = {}
    for name,digest in lock["predictions_sha256"][split].items():
        path = W/"pred"/split/f"{name}.npy"
        assert sha(path)==digest
        out[name] = np.load(path,allow_pickle=False)
    return out


def array(rows):
    import data
    with gzip.open(data.RAW/"family.gz","rt") as f:
        for line in f:
            if line.strip()=="^SAMPLE = GSM343273":
                break
        header = "".join(iter(lambda:next(f),"!sample_table_begin\n"))
    assert "!Sample_platform_id = GPL7641" in header
    assert "(ES pool)" in header and "#VALUE = log2 ratio (reconstituted/input)" in header
    wanted = {u:s for s,_,_,ids in rows for u in ids.split(",")}
    assert len(wanted)==2412
    platform = list(data.soft("GPL7641"))
    by_id = {r["ID"]:r for r in platform}
    assert len(by_id)==len(platform)==44290
    count = Counter(r["ProbeUID"] for r in platform)
    assert all(count[k]==1 for k in wanted)
    annotated = {r["ID"]:r["SEQUENCE"] for r in data.supplement("annot.gz") if r["ID"] in wanted}
    sequenced = {r["ProbeUID"]:r["Sequence"] for r in data.supplement("seq.gz")
                 if r["ProbeUID"] in wanted}
    assert annotated==sequenced and wanted.keys()==annotated.keys()
    values, seen, matched = {},set(),set()
    for r in data.soft("GSM343273"):
        spot = r["ID_REF"]
        assert spot not in seen
        seen.add(spot)
        m = by_id[spot]
        uid = m["ProbeUID"]
        if uid not in wanted:
            continue
        assert uid not in matched
        matched.add(uid)
        assert m["Source"]=="Yeast" and m["ControlType"]=="0" and m["ProbeName"].startswith("ES_")
        seq = annotated[uid]
        assert len(seq)==150 and seq[69:129]==m["SEQUENCE"] and data.canonical(seq)==wanted[uid]
        value = r["VALUE"].strip()
        if value.lower() in ("","null","na","nan","n/a"):
            continue
        v = float(value)
        if np.isfinite(v):
            values[uid] = v
    assert seen==by_id.keys() and matched==wanted.keys()
    result = []
    for _,_,_,ids in rows:
        vals = [values[u] for u in ids.split(",") if u in values]
        result.append(statistics.mean(vals) if vals else np.nan)
    return np.array(result),dict(spots=len(seen),uids=len(matched),finite_uids=len(values),
        excluded_uids=len(matched)-len(values),excluded_groups=int(np.isnan(result).sum()),
        ids_equal_uid=sum(k==p["ProbeUID"] for k,p in by_id.items() if p["ProbeUID"] in wanted),
        direction="log2(reconstituted/input)")


def compare_stage1(lock, report, bootstrap):
    # Match points and the original 2,000-draw block intervals independently.
    legacy = read(S/"results/test.json")
    names = list(report["models"])
    err = []
    for key in lock["stage1"]:
        for metric in ("rho","pearson","rmse"):
            if metric in report["models"][key]:
                field = "spearman" if metric=="rho" else metric
                err.append(abs(report["models"][key][metric]-legacy["points"][key][field]))
        k = names.index(key)
        reference = names.index("patch")
        for vals,target in [(bootstrap[:2000,k],legacy["ci95"][key]["spearman"])]:
            err.extend(abs(np.quantile(vals,[.025,.975])-target))
        if k!=reference:
            paired = bootstrap[:2000,reference]-bootstrap[:2000,k]
            err.extend(abs(np.quantile(paired,[.025,.975])-legacy["hl_minus"][key]["ci95"]))
    assert max(err)<1e-10
    return dict(models=len(lock["stage1"]),resamples=2000,max_abs_disagreement=float(max(err)))


def external(lock):
    predictions = load_predictions(lock,"external")
    obs = short()
    sheet = load_workbook(W/"S1.xlsx", data_only=True)["mmc2"]
    assert sheet["C1"].value=="ddG"
    assert all(str(sheet[f"B{i}"].value)==name and sheet[f"E{i}"].value.upper()==s
               for name,s,i in obs)
    y = np.array([-float(sheet[f"C{i}"].value) for _,_,i in obs])
    assert len(y)==37 and np.isfinite(y).all()
    output = {}
    for key,ix in subsets(obs).items():
        cluster = np.array(groups([obs[i][1] for i in ix]))
        output[key],_ = assess(y[ix],{n:v[ix] for n,v in predictions.items()},
                        np.zeros(len(ix),int),cluster,"gc",external=True)
    return output


def long_table(reports):
    entries = []
    for dataset,report in reports.items():
        for name,d in report["models"].items():
            row = dict(dataset=dataset,n=report["n"],blocks=report["blocks"],model=name,
                       spearman=d["rho"],pearson=d.get("pearson"),rmse=d.get("rmse"),
                       contrast=report["contrast"],delta=d["delta"])
            for field in ("rho_ci","delta_ci","chrom_rho_ci","chrom_delta_ci"):
                for k in ("lo","hi","invalid"):
                    row[field+"_"+k] = d.get(field,{}).get(k)
            entries.append(row)
    return entries


def main():
    lock = verify()
    use(S)
    import data
    data.fetch()
    rows = cohort("test")
    chrom,block = (np.array([r[i] for r in rows]) for i in [1,2])
    predictions = load_predictions(lock,"test")
    seq, seq_meta = data.outcomes(rows)
    seq = np.asarray(seq)
    assay, assay_meta = array(rows)
    print("Matched",seq_meta,assay_meta,flush=True)
    reports = {}
    reports["sequencing"], boot = assess(seq,predictions,chrom,block,"A30b",sequence=True)
    check = compare_stage1(lock,reports["sequencing"],boot)
    print("Stage one matched",check,flush=True)
    valid = np.isfinite(assay)
    preds = {k:v[valid] for k,v in predictions.items()}
    preds["sequencing_readout"] = seq[valid]
    reports["array"],_ = assess(assay[valid],preds,chrom[valid],block[valid],"A30b")
    reports.update(external(lock))
    summary = dict(sequencing=seq_meta, array=assay_meta, stage1=check)
    dump(R/"coverage.json",summary)
    dump(R/"outcomes.json",reports)
    table(R/"outcomes.csv",long_table(reports))
    print("All endpoints complete",flush=True)


if __name__=="__main__":
    main()
