"""Fit locked methods in separate interpreters. No test or free-energy labels."""
from shared import A,B,S,W,R,read,cohort,dev,dump,incompatible,measure,save,use,visible
from outside import short
import sys
import pickle
import copy

import numpy as np
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge

train, y = visible("train")
valid, target = visible("dev")
queries = [r[0] for r in cohort("test")]


def benchmark(name, fn, expected, report, fit=None):
    v, dv = measure(fn,valid)
    stats = dev(v,target,expected)
    p, inf = measure(fn,queries)
    save(name,p)
    report[name] = dict(dev=stats, fit=fit, dev_inference=dv, test_inference=inf)
    return v


def phase1():
    use(S)
    import policy
    from suite import assert_locked_inputs, winners
    actual = assert_locked_inputs()
    legacy = read("results/freeze.json")
    fits = read("local/development.json")
    assert actual["contestants"] == legacy["contestants"]
    assert winners(fits)==legacy["selections"]
    assert all(actual["sha256"][k] == h for k,h in legacy["sha256"].items()
               if k!="local/development.json")  # contains machine timings
    report = {}
    for name in legacy["contestants"]:
        # Only load locally generated fits matching the original frozen hashes.
        state = pickle.loads((S/"local/runs"/name/"fit.pkl").read_bytes())
        pred = lambda seq: policy.predict(name,state,seq)
        key = {k:fits[name][k] for k in ["fit_sec","dev_sec","cpu_sec","peak_rss_kib","state_bytes"]}
        p = benchmark(name,pred,fits[name]["dev"],report,key)
        np.testing.assert_allclose(p,np.load(S/"local/runs"/name/"dev.npy"),atol=1e-10,rtol=0)
        if name in ("ml3","patch","mlsmooth","nnlong","nncnn7"):
            report[name]["147_rejected"] = incompatible(pred)
    dump(R/"stage1.json",dict(replayed=len(fits),selection=winners(fits),models=report))


def author_a():
    use(A)
    import policy
    import learn
    from features import DNA, cols
    from ablate import DROP
    from rounds.r00 import specs
    report = {}
    model, fit = measure(policy.fit_locked)
    pred = lambda seq: policy.predict(model,seq)
    benchmark("A30b",pred,read("logs/30b.json")["dev"],report,fit)
    report["A30b"]["147_rejected"] = incompatible(pred)
    spec = policy.SPEC
    mask = np.concatenate([
        np.repeat(k in DROP["no_direction"],len(DNA([train[0]]).block(k)[0]))
        for k in (t.split(":")[0] for t in spec.blocks.split())])
    assert mask.shape==(219,)
    def design(seq):
        x,pen = spec.design(seq)
        x[:,mask] = 0.
        return x,pen
    def reduced():
        x,pen = design(train)
        return learn.train(spec,x,y,pen)[0]
    drop, fit = measure(reduced)
    old = read("ablation.json")
    benchmark("no_direction",lambda seq:learn.predict(spec,drop,design(seq)[0]),
              old["no_direction"]["dev"],report,fit)
    def remove_trees(seq):
        x = spec.design(seq)[0]
        (robust,_),local = model
        base = learn.affine(robust[1],cols(x,learn.nonlinear(x,robust[0])))
        return .5*(base+learn.local_predict(local,x,"vary"))
    benchmark("no_residual_forests",remove_trees,old["no_residual_forests"]["dev"],
              report,"shares A30b fit")
    for ref,sp in zip(("00c","00d"),specs[2:],strict=True):
        def train_ref():
            x,pen = sp.design(train)
            return learn.train(sp,x,y,pen)[0]
        fitted, fit = measure(train_ref)
        benchmark("A_"+ref,lambda seq:learn.predict(sp,fitted,sp.design(seq)[0]),
                  read(f"logs/{ref}.json")["dev"],report,fit)
    dump(R/"advanced.json",report)


def author_b():
    use(B)
    from submission import fit, predict
    from candidates import PLANS
    from core import encode
    from prepare import key
    # The B finalist never sees the held-out sequences.
    model, elapsed = measure(fit)
    stats = dev(predict(model,valid),target,read("records/30b.json")["evaluations"][-1])
    report = dict(development_only=dict(dev=stats, fit=elapsed,
                  rejected_147=incompatible(predict,model)))
    def reference():
        return copy.deepcopy(PLANS["ref"][1]).fit(encode(train),y)
    baseline, fit_cost = measure(reference)
    def apply(seq):
        return baseline.predict(encode([key(s) for s in seq]))
    benchmark("B_ref",apply,read("records/ref.json")["evaluations"][-1],report,fit_cost)
    dump(R/"reference.json",report)


def gc(seqs):
    return np.array([(s.count("G")+s.count("C"))/len(s) for s in seqs])


def freq3(seqs):
    size = len(seqs[0])
    assert all(len(s)==size for s in seqs)
    table = np.full(256,-1,dtype=np.int32)
    table[list(b"ACGT")] = np.arange(4)
    codes = table[np.frombuffer("".join(seqs).encode(),np.uint8)].reshape(-1,size)
    assert codes.min()>=0
    words = 16*codes[:,:-2]+4*codes[:,1:-1]+codes[:,2:]
    w = np.arange(64)
    lookup = np.unique(np.minimum(w,63-16*(w%4)-4*(w//4%4)-w//16),return_inverse=True)[1]
    ix = np.arange(len(seqs))[:,None]*32+lookup[words]
    return np.bincount(ix.ravel(),minlength=32*len(seqs)).reshape(len(seqs),32)/(size-2)


def transport():
    assert read(R/"outside.json")["candidate_pairs"]==23069
    ext = [r[1] for r in short()]
    report = {}
    for degree,name in [(1,"gc"),(2,"gc2")]:
        fit, cost = measure(lambda:np.polyfit(gc(train),y,degree))
        fn = lambda seq:np.polyval(fit,gc(seq))
        if degree==2:
            benchmark(name,fn,None,report,cost)
        else:
            np.testing.assert_array_equal(fn(valid),np.load(S/"local/runs/gc/dev.npy"))
            report[name] = dict(fit=cost,dev=dev(fn(valid),target))
        values, report[name]["external_inference"] = measure(fn,ext)
        save(name,values,"external")
    model, cost = measure(lambda:make_pipeline(StandardScaler(),Ridge(alpha=100,solver="cholesky"))
                           .fit(freq3(train),y))
    p = model.predict(freq3(valid))
    delta = float(abs(p-np.load(S/"local/runs/ml3/dev.npy")).max())
    assert delta < 1e-10
    pred, inf = measure(lambda:model.predict(freq3(ext)))
    report["freq3"] = dict(fit=cost,dev=dev(p,target),max_dev_abs_diff_vs_ml3=delta,
                           external_inference=inf)
    save("freq3",pred,"external")
    dump(R/"transfer.json",report)


if __name__=="__main__":
    {"A":author_a,"B":author_b,"S":phase1,"external":transport}[sys.argv[1]]()
