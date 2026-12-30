"""Independent arithmetic, commit provenance, duplication screens and cost audit."""
from shared import W,A,B,S,R,PINS,read,sha,table,dump,cohort,visible
from collections import Counter
import csv
import hashlib
import math
import pickle
import re
import subprocess
import sys
import itertools
import numpy as np

sys.path.insert(0,str(B))
from candidates import PLANS

IDS = [f"{i:02d}{letter}" for i in range(1,31) for letter in "abc"]


def git(*args):
    return subprocess.check_output(["git",*args])


def provenance():
    # Source as stored in each allowed history. No reference to other tips.
    hashes = {}
    for name in ["learn.py","features.py","search.py"]:
        commits = git("log",PINS["A"],"--format=%H","--",name).decode().splitlines()
        hashes[name] = {hashlib.sha256(git("show",c+":"+name)).hexdigest() for c in commits}
    for path in (A/"logs").glob("*.json"):
        if path.stem.startswith("r"):
            continue
        for file, reported in read(path)["code"].items():
            if file in hashes:
                assert reported in hashes[file]
            else:
                assert reported == sha(A/file)
    versions = git("log",PINS["B"],"--format=%H","--","candidates.py").decode().splitlines()
    old = {hashlib.sha256(git("show",c+":candidates.py")).hexdigest() for c in versions}
    code = (B/"candidates.py").read_bytes()
    for path in (B/"records").glob("*.json"):
        r = read(path)
        assert hashlib.sha256(code[:r["source_bytes"]]).hexdigest()==r["program_sha256"] in old
    return dict(A_distinct_revisions={k:len(v) for k,v in hashes.items()},B_prefixes=len(old))


def partitions():
    a,b = read(A/"data-lock.json"),read(B/"partitions.json")
    parts = read(S/"results/split.json")["partitions"]
    for file,source in [("audit","split"),("leakage","leakage")]:
        assert sha(S/f"local/{file}.json")==sha(S/f"results/{source}.json")
    out = {}
    for key in ("train","dev","test"):
        rows = cohort(key)
        info = out[key] = dict(n=len(rows),blocks=len(set(r[2] for r in rows)),
            metadata_sha256=parts[key]["sha256"])
        if key=="test":
            continue
        assert info["metadata_sha256"] == a[key]["phase1_tsv"] == b[key]["partition_sha256"]
        path = A/f"local/{key}.tsv"
        assert sha(path) == sha(B/f".local/{key}.tsv")==a[key]["sha256"]==b[key]["data_sha256"]
        info["labeled_sha256"] = sha(path)
        s,c,g,y = zip(*csv.reader(path.read_text().splitlines(),delimiter="\t"))
        assert list(zip(s,map(int,c),map(int,g))) == [r[:3] for r in rows]
        np.testing.assert_array_equal(np.array(y,float),visible(key)[1])
        if key=="train":
            counts = Counter(map(int,c))
            folds = [[],[],[]]
            for ch in sorted(counts,key=lambda ch:(-counts[ch],ch)):
                min(folds,key=lambda f:sum(counts[i] for i in f)).append(ch)
            info["held_chromosomes"] = list(map(sorted,folds))
            assert info["held_chromosomes"] == [[3,5],[2,4,11],[9,10,12,15]]
    return out


def native(author, subset):
    if author=="A":
        return min(subset,key=lambda r:(-r["score"],r["size"],r["id"]))
    top = max(r["score"] for r in subset)
    return min([r for r in subset if r["score"]>=top-1e-9],key=lambda r:(-r["cv"],r["id"]))


def inspect(author):
    aa = author=="A"
    base = A if aa else B
    ledger = list(csv.DictReader((base/"ledger.csv").read_text().splitlines()))
    refs = ["00a","00b","00c","00d"] if aa else ["ref"]
    assert [r["id"] for r in ledger] == refs + IDS
    if aa:
        replay = re.findall(r"^(\d\d[a-d])  S ",(W/"a.log").read_text(),re.M)
    else:
        log = (W/"b.log").read_text()
        assert log.count("Replay agrees")==91
        replay = re.findall(r"^(\d\d[a-c]|ref) [0-9.]+ .+ folds ",log,re.M)
    assert sorted(replay)==sorted(refs+IDS)
    families, configs, rows, cpu, timings = Counter(), set(), [], [], []
    for r in ledger:
        k = r["id"]
        if aa:
            m = read(A/f"logs/{k}.json")
            config = (m["spec"]["fit"], m["spec"]["blocks"], m["spec"]["alpha"])
            family = config[0]
            scores = m["folds"]+[m["dev"]]
            v = [s["rho"] for s in scores]
            cost = sum(a["cpu"] for a in m["resources"].values())
            times = (float(r["fit_with_features_s"]),float(r["dev_with_features_s"]))
            size = m["scalars"]
        else:
            m = read(B/f"records/{k}.json")
            config = pickle.dumps(PLANS[k][1],protocol=5)
            family = type(PLANS[k][1]).__name__
            scores = m["evaluations"]
            assert [s["chromosomes"] for s in scores]==[[3,5],[2,4,11],[9,10,12,15],[1,7,14]]
            v = [s["spearman"] for s in scores]
            cost = sum(a["fit_cpu_s"]+a["predict_cpu_s"] for a in scores)
            times = (float(r["fit_s"]),float(r["predict_s"]))
            size = 0
        assert m["id"]==k and config not in configs
        configs.add(config)
        cv = np.mean(v[:3]).item()
        d = v[-1]
        score = (cv+d)/2 if aa else (2*cv+d)/3
        assert len(v)==4 and all(math.isfinite(t) and abs(t)<=1 for t in v)
        assert all(math.isfinite(s["pearson"]) and math.isfinite(s["rmse"]) for s in scores)
        assert abs(float(r["S" if aa else "score"])-score)<1e-12
        assert d == float(r["dev_rho" if aa else "dev"])
        if k in refs:
            continue
        rows.append(dict(id=k,cv=cv,dev=d,score=score,size=size))
        families[family] += 1
        cpu.append(cost)
        timings.append(times)
    winner = native(author, rows)
    assert winner["id"]=="30b"
    runner = native(author, [r for r in rows if r!=winner])
    curve = []
    for i,r in enumerate(rows,1):
        leader = native(author,rows[:i])
        raw = max(rows[:i],key=lambda v:v["dev"])
        curve.append(dict(author=author,valid=i,proposal=r["id"],
            proposal_dev=r["dev"],proposal_cv=r["cv"],proposal_score=r["score"],
            native_id=leader["id"],native_score=leader["score"],native_dev=leader["dev"],
            native_cv=leader["cv"],raw_best_id=raw["id"],raw_best_dev=raw["dev"]))
    summary = dict(eligible=len(rows),replayed_with_references=len(replay),
        distinct_configs_including_references=len(configs),references=refs,
        families=dict(families),fit_evaluations=len(rows)*4,
        total_logged_search_cpu_s=sum(cpu),median_train_dev_wall_s=np.median(timings,axis=0).tolist(),
        winner_train_dev_wall_s=timings[IDS.index("30b")],
        winner_gap=winner["score"]-runner["score"],runner_up=runner["id"])
    if aa:
        issues = [read(p) for p in (A/"logs").glob("failed-*.json")]
        summary["failed_attempts"] = [(r["id"],r["error"]) for r in issues]
        assert summary["failed_attempts"] == [("02c","ValueError")]
        assert issues[0]["spec"] == read(A/"logs/02c.json")["spec"]
        src = read(A/"costs.json")
        assert abs(sum(cpu)-src["search"]["worker_cpu_total_s"])<1e-6
        summary["elapsed_author_s"] = src["elapsed_to_selection_s"]
        summary["peak_worker_kib"] = src["search"]["peak_worker_kib"]
        summary["longest_streak"] = max(read(A/f"logs/r{i:02d}.json")["stale"] for i in range(1,31))
    else:
        assert not (B/"records/errors.jsonl").exists()
        summary["failed_attempts"] = []
        src = read(B/"freeze.json")
        assert abs(sum(cpu)-src["candidate_fit_cpu_s"]-src["candidate_prediction_cpu_s"])<1e-5
        summary["elapsed_author_s"] = src["elapsed_to_last_proposal_s"]
        summary["peak_worker_kib"] = src["peak_worker_rss_kib"]
        summary["longest_streak"] = src["max_streak"]
    return curve,summary


if __name__=="__main__":
    report = dict(inputs=PINS,provenance=provenance(),split=partitions())
    traces = []
    for name in ["A","B"]:
        curve,report[name] = inspect(name)
        traces.extend(curve)
    report["near_duplicate_pairs"] = sum(
        abs(x["proposal_cv"]-y["proposal_cv"])<1e-6 and abs(x["proposal_dev"]-y["proposal_dev"])<1e-6
        for x,y in itertools.combinations(traces,2))
    assert report["near_duplicate_pairs"]==0
    assert traces[89]["native_dev"]>traces[-1]["native_dev"]
    table(R/"trajectory.csv", traces)
    table(R/"checkpoints.csv",[r for r in traces if r["valid"] in [10,20,40,60,90]])
    dump(R/"audit.json",report)
