"""Identical resamples for every model. Ties are re-ranked after replication."""
from shared import np
from scipy.stats import rankdata, spearmanr
from itertools import product

B_REPS = 5000
SEED = 1362209


def ranks(z):
    r = rankdata(z, axis=0, method="average")
    r -= r.mean(0)
    with np.errstate(divide="ignore",invalid="ignore"):
        r /= np.sqrt((r*r).sum(0))
    return r[:,0] @ r[:,1:]


def ci(x):
    a = x[np.isfinite(x)]
    if not len(a):
        return dict(lo=None,hi=None,invalid=len(x))
    lo,hi = np.quantile(a,[.025,.975])
    return dict(lo=float(lo),hi=float(hi),invalid=len(x)-len(a))


def block_draws(chrom,group,n):
    rng = np.random.default_rng(SEED)
    units = []
    for c in np.unique(chrom):
        bucket = [np.flatnonzero(group==g) for g in np.unique(group[chrom==c])]
        assert all((chrom[ix]==c).all() for ix in bucket)
        units.append(bucket)
    for _ in range(n):
        yield np.concatenate([bucket[j] for bucket in units
                              for j in rng.integers(len(bucket),size=len(bucket))])


def chrom_draws(chrom):
    strata = [np.flatnonzero(chrom==c) for c in np.unique(chrom)]
    for draw in product(range(len(strata)),repeat=len(strata)):
        yield np.concatenate([strata[i] for i in draw])


def assess(y, predictions, chrom, group, ref, *, sequence=False, external=False, n=B_REPS):
    z = np.column_stack([y,*predictions.values()])
    assert len(z)==len(chrom)==len(group) and np.isfinite(z).all()
    names = list(predictions)
    j = names.index(ref)
    estimates = ranks(z)
    for k in range(len(names)):
        assert abs(estimates[k]-spearmanr(y,z[:,k+1]).statistic)<1e-11
    boot = np.array([ranks(z[ix]) for ix in block_draws(chrom,group,n)])
    if sequence:
        whole = np.array([ranks(z[ix]) for ix in chrom_draws(chrom)])
        assert whole.shape == (256,len(names))
    by_chrom = {}
    if len(set(chrom))>1:
        for c in np.unique(chrom):
            keep = chrom==c
            values = ranks(z[keep])
            by_chrom[str(c)] = dict(n=int(keep.sum()),blocks=len(set(group[keep])),
                                  rho={key:float(v) for key,v in zip(names,values)})
    rows = {}
    sign = -1 if external else 1
    for k,name in enumerate(names):
        row = rows[name] = dict(rho=float(estimates[k]),rho_ci=ci(boot[:,k]),
                          delta=float(sign*(estimates[j]-estimates[k])),
                          delta_ci=ci(sign*(boot[:,j]-boot[:,k])))
        if sequence:
            row["chrom_rho_ci"] = ci(whole[:,k])
            row["chrom_delta_ci"] = ci(whole[:,j]-whole[:,k])
            p = z[:,k+1]
            row["pearson"] = float(np.corrcoef(p,y)[0,1])
            if name not in ("Kaplan","zero"):
                row["rmse"] = float(np.sqrt(np.mean((p-y)**2)))
    return dict(n=len(y),blocks=len(set(group)),draws=n,bootstrap_seed=SEED,
                contrast=("model minus "+ref) if external else (ref+" minus model"),
                models=rows,by_chrom=by_chrom), boot
