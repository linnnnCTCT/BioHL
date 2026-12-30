"""Train only on the custodian's FIT files. Run separately for each audit fold."""
import os
for var in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
            'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[var] = '1'

import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import sys
import math
import numpy as np
from scipy.linalg import solve
from scipy.stats import spearmanr, rankdata
from itertools import combinations

sys.path.insert(0, str(Path(__file__).resolve().parent / '28'))
from predict import AA, pair_features, read_records, estimate, shared, paired_representation, directional, segment_data, INDEX

EXPECTED = {
    'FIT.csv': '2d1258fab2a692847edd600657b1024b046f3db471f83bba14eb4eb030f96b14',
    'FIT_labels.csv': '5139b09b1a6b4d798a23ab69b8ad1cbc62d1b0911b45bd640b3f2cd07b2efdbb',
}


def load_fit(root):
    for filename, digest in EXPECTED.items():
        if hashlib.sha256((root / filename).read_bytes()).hexdigest() != digest:
            raise ValueError('Expected the exact authorized FIT input: ' + filename)
    with (root / 'FIT_labels.csv').open(encoding='utf-8-sig', newline='') as f:
        labels = {}
        for r in csv.DictReader(f):
            if r['id'] in labels:
                raise ValueError('Duplicate label')
            labels[r['id']] = float(r['ddg'])
    data = []
    groups = defaultdict(set)
    for r, seq, i, pair in read_records(root / 'FIT.csv'):
        group, pid = r['cluster_id'], r['protein_id']
        groups[group].add(pid)
        data.append((seq, i, pair, labels.pop(r['id']), group, pid))
    if labels or len(data) != 215731 or len(groups) != 123:
        raise ValueError('FIT alignment failed')
    # Canonical numerical processing order. IDs never affect the features.
    data.sort(key=lambda row: row[:3])
    if len({r[:3] for r in data}) != len(data):
        raise ValueError('Duplicated measurement keys')
    loads = [0, 0, 0]
    partition = {}
    for group in sorted(groups, key=lambda g: (-len(groups[g]), g)):
        k = loads.index(min(loads))
        partition[group] = k
        loads[k] += len(groups[group])
    fold = np.array([partition[r[4]] for r in data])
    pid = np.array([r[5] for r in data])
    if len(set(pid)) != sum(loads) or sum(loads) != 239:
        raise ValueError('Protein found in multiple clusters')
    y = np.array([r[3] for r in data], dtype=float)
    pair = np.array([r[2] for r in data], dtype=int)
    covar = np.array([shared(r[0],r[1]) for r in data], dtype=float)
    if not np.isfinite(covar).all() or not np.isfinite(y).all():
        raise ValueError('Non-finite FIT input')
    return data, pair, covar, y, fold, pid


def shrink(pair, y):
    """A01. Fixed-pseudocount directional substitution mean."""
    n = np.bincount(pair, minlength=400).reshape(20, 20)
    total = np.bincount(pair, weights=y, minlength=400).reshape(20, 20)
    mu = y.mean()
    centered = total - mu * n
    from_wt = centered.sum(1) / (n.sum(1) + 200.)
    to_mut = centered.sum(0) / (n.sum(0) + 200.)
    prior = mu + from_wt[:, None] + to_mut[None, :]
    return ((total + 40. * prior) / (n + 40.)).ravel()


def ridge(pair, x, residual, offset, strength=1.):
    """A02. Accumulate normal equations by pair, without a giant sparse design."""
    mu, sd = x.mean(0), x.std(0)
    sd[sd < 1.e-10] = 1.
    z = (x - mu) / sd
    d = z.shape[1]
    penalty = [4500.] + [13000.] * 20 + [2400.] * 20 + [3500., 6500.]
    gram = np.diag(np.repeat(penalty, d)*strength)
    target = np.zeros(len(penalty) * d)
    combining = np.zeros((400, len(penalty)))
    xbar = offset[pair].mean()
    index = np.argsort(pair, kind='stable')
    counts = np.bincount(pair, minlength=400)
    cut = np.cumsum(np.r_[0, counts])
    for k in range(400):
        w, m = divmod(k, 20)
        roles = (0, 1+w, 21+m, 41, 42)
        scales = (1., 1., 1., offset[k]-xbar, abs(pair_features(k)[20]))
        combining[k, list(roles)] = scales
        if not counts[k]:
            continue
        take = index[cut[k]:cut[k+1]]
        t = z[take]
        xx, xy = t.T @ t, t.T @ residual[take]
        for a, u in zip(roles, scales):
            sl_a = slice(a*d, (a+1)*d)
            target[sl_a] += u * xy
            for b, v in zip(roles, scales):
                gram[sl_a, b*d:(b+1)*d] += (u * v) * xx
    coef = solve(gram, target, assume_a='pos', check_finite=True).reshape(len(penalty), d)
    slopes = combining @ coef
    return {'kind':'02', 'offset':offset.tolist(), 'mu':mu.tolist(),
            'sd':sd.tolist(), 'slopes':slopes.tolist()}


def predict_ridge(model, pair, x):
    z = (x - model['mu']) / model['sd']
    return np.asarray(model['offset'])[pair] + (np.asarray(model['slopes'])[pair] * z).sum(1)


def rank_target(y, ids):
    # Midrank target on training proteins only. No group data are needed at prediction.
    q = np.empty_like(y)
    for protein in sorted(set(ids)):
        ii = ids == protein
        q[ii] = math.sqrt(12.) * ((rankdata(y[ii], method='average') - .5)/ii.sum() - .5)
    return q


def calibrate(model, y, raw):
    gamma = .55
    v = np.exp(gamma*raw)
    z = v-v.mean()
    b = (z @ (y-y.mean())) / (z @ z)
    if not b > 0:
        raise ValueError('Invalid rank direction')
    model.update(a=float(y.mean()-b*v.mean()), b=float(b), gamma=gamma)


def energy(model, raw):
    return model['a'] + model['b']*np.exp(model['gamma']*raw)


def site_groups(rows,idx):
    # The training rows were sorted by (WT, position, pair).
    ix=np.array([i==0 or rows[j][:2]!=rows[idx[i-1]][:2] for i,j in enumerate(idx)])
    return idx[ix],np.cumsum(ix)-1


def modes_of_covariance(rows,idx,pair,r):
    # Only joint measurements enter each product. Missing entries have zero weight.
    sites,group=site_groups(rows,idx)
    centered=r-(np.bincount(group,weights=r)/np.bincount(group))[group]
    mul=np.zeros((len(sites),20))
    present=np.zeros_like(mul)
    mul[group,pair%20]=centered
    present[group,pair%20]=1.
    assert present.sum()==len(idx)
    cross=mul.T@mul
    count=present.T@present
    moments=np.divide(cross,count,out=np.zeros_like(cross),where=count>0)
    p=np.eye(20)-np.ones((20,20))*.05
    gram=p@moments@p
    val,vec=np.linalg.eigh((gram+gram.T)*.5)
    assert val[-3]>0
    return centered,np.sqrt(20.)*vec[:,-3:]


def mode_statistics(rows,idx,pair,x,resid,base):
    centered,loadings=modes_of_covariance(rows,idx,pair,resid)
    z=(x-base['mu'])/base['sd']
    d=x.shape[1]
    blocks=[]
    for wt in range(20):
        take=np.flatnonzero(pair//20==wt)
        xx=z[take]
        ll=loadings[pair[take]%20]
        design=(ll[:,:,None]*xx[:,None,:]).reshape((len(take),3*d))
        blocks.append((design.T@design,design.T@centered[take]))
    return loadings,blocks


GROUPS=('ILVM','FWY','KRH','DE','NQ','ST','A','C','G','P')


def mode_slopes(base,stats,method):
    loadings,blocks=stats
    slopes=np.array(base['slopes'])
    d=len(base['mu'])
    groups=AA if method=='independent' else GROUPS
    shift=7 if method=='shifted' else 0
    assert sorted(''.join(groups))==list(AA)
    for g in groups:
        classes=[(INDEX[aa]+shift)%20 for aa in g]
        size=len(classes)
        prior=.45*np.eye(size)+.55*np.ones((size,size))
        penalty=13000.*np.linalg.inv(prior)
        gram=np.kron(penalty,np.eye(3*d))
        target=[]
        for slot,w in enumerate(classes):
            sl=slice(3*d*slot,3*d*(slot+1))
            gram[sl,sl]+=blocks[w][0]
            target.append(blocks[w][1])
        coef=solve(gram,np.concatenate(target),assume_a='pos').reshape(size,3,d)
        for w,v in zip(classes,coef):
            slopes[20*w:20*w+20]+=loadings@v
    return slopes.tolist()


def count_chain(seq):
    """Observed and composition-reference counts by separation and path class."""
    n=len(seq)
    codes=np.array([INDEX[a] for a in seq])
    counts=np.bincount(codes,minlength=20).astype(float)
    ref=(np.outer(counts,counts)-np.diag(counts))/(n*(n-1))
    paths=segment_data(seq,(1,1))[1]
    data=np.zeros((2,6,3,20,20))
    for (i,j),p in paths.items():
        data[0,j-i-1,:,codes[i],codes[j]]+=p
    mass=data[0].sum((2,3))
    assert np.allclose(mass.sum(1),np.maximum(n-np.arange(1,7),0))
    data[1]=mass[:,:,None,None]*ref
    return data


def score_table(data,split):
    if not split:
        data=data.sum(2,keepdims=True)
    smooth=12./data.shape[2]
    return np.log((data[0]+smooth)/(data[1]+smooth)).tolist()


def table_features(rows,idx,full_table,subtract=None,split=True):
    x=np.empty((len(idx),36))
    last=None
    for k,j in enumerate(idx):
        seq,i,pair=rows[j][:3]
        if seq!=last:
            if subtract is None:
                table=full_table
            else:
                total,by_chain=subtract
                table=score_table(total-by_chain[seq],split)
            last=seq
        x[k]=directional(seq,i,pair,table)
    return x


def cluster_average(rows, check, obs, ids, predictions):
    groups = {rows[k][5]: rows[k][4] for k in check}
    results = {}
    for name, p in predictions.items():
        by_cluster = defaultdict(list)
        for protein, cluster in groups.items():
            m = ids==protein
            by_cluster[cluster].append(float(spearmanr(obs[m],p[m]).statistic))
        results[name] = float(np.mean([np.mean(v) for v in by_cluster.values()]))
    return results


def metrics(y, yhat, ids):
    by_protein = []
    for protein in sorted(set(ids)):
        mask = ids == protein
        rho = float(spearmanr(y[mask], yhat[mask]).statistic)
        if not math.isfinite(rho):
            raise ValueError('Undefined protein correlation')
        by_protein.append(rho)
    err = yhat - y
    return {'median_rho':float(np.median(by_protein)), 'mean_rho':float(np.mean(by_protein)),
            'mae':float(np.abs(err).mean()), 'rmse':float(np.sqrt((err*err).mean())),
            'pearson':float(np.corrcoef(y, yhat)[0, 1])}


def matched_errors(rows, idx, y, predictions):
    """After prediction only. Compare within-site differences on observed FIT holdouts."""
    by_site = defaultdict(dict)
    for j, row_idx in enumerate(idx):
        _, site, pair, _, _, pid = rows[row_idx]
        w, m = divmod(pair, 20)
        by_site[pid, site, AA[w]][AA[m]] = j
    contrasts = {'P_minus_A': [], 'D_minus_ILV': [], 'flip_minus_retain': []}
    for (pid, _, w), d in by_site.items():
        if 'P' in d and 'A' in d:
            contrasts['P_minus_A'].append((pid, d['P'], [d['A']]))
        controls = [d[m] for m in 'ILV' if m in d]
        if w in 'ILV' and 'D' in d and controls:
            contrasts['D_minus_ILV'].append((pid, d['D'], controls))
        if w in 'DEKR':
            same, opp = ('DE','KR') if w in 'DE' else ('KR','DE')
            controls = [d[m] for m in same if m in d]
            if controls:
                for m in opp:
                    if m in d:
                        contrasts['flip_minus_retain'].append((pid, d[m], controls))
    out = {}
    for name, matches in contrasts.items():
        out[name] = {'n_sites':len(matches), 'error':{}}
        for model, p in predictions.items():
            dist = defaultdict(list)
            error = p - y
            for pid, k, controls in matches:
                dist[pid].append(error[k] - sum(error[j] for j in controls)/len(controls))
            out[name]['error'][model] = {
                'protein_mean_abs':float(np.mean([np.abs(v).mean() for v in dist.values()])),
                'protein_mean_signed':float(np.mean([np.mean(v) for v in dist.values()]))}
    return out


def order_accuracy(ids, pair, truth, pred):
    # Same protein and same ordered substitution, distinct WT positions.
    group = defaultdict(list)
    for i, key in enumerate(zip(ids, pair)):
        group[key].append(i)
    comparisons = [(i,j) for block in group.values() for i,j in combinations(block, 2)
                   if truth[i] != truth[j]]
    i, j = np.array(comparisons, dtype=int).T
    _, g = np.unique(ids[i], return_inverse=True)
    n = np.bincount(g)
    direction = np.sign(truth[i]-truth[j])
    def score(y):
        value = .5 + .5*direction*np.sign(y[i]-y[j])
        return float((np.bincount(g, weights=value)/n).mean())
    return dict(n_proteins=len(n), n_pairs=len(i), accuracy={k:score(p) for k,p in pred.items()})


def dump(path, obj):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(obj, separators=(',', ':'), sort_keys=True,
                               allow_nan=False) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fit-dir', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--fold', type=int, choices=range(3))
    args = parser.parse_args()
    rows, pairs, c_all, y_all, folds, pid = load_fit(args.fit_dir)
    audit = args.fold is not None
    use = (folds != args.fold) if audit else np.ones(len(pairs), dtype=bool)
    pair, c, y = pairs[use], c_all[use], y_all[use]
    training = np.flatnonzero(use)
    check = np.flatnonzero(~use) if audit else np.arange(0, len(pairs), 13)
    hpair, hx, hy = pairs[check], c_all[check], y_all[check]
    q = rank_target(y, pid[use])
    offset = shrink(pair, q)
    residual = q - offset[pair]
    base = ridge(pair, c, residual, offset)
    u, v = predict_ridge(base, pair, c), predict_ridge(base, hpair, hx)
    calibrate(base, y, u)
    adjustments=q-u
    def make_features(fn,idx):
        return np.array([fn(*rows[i][:3]) for i in idx])
    xp=make_features(paired_representation,training)
    hp=make_features(paired_representation,check)

    def correction(x,h,code):
        adj=ridge(pair,x,adjustments,offset,strength=2.)
        adj['offset']=[0.]*400
        mod=dict(base,kind=code,adjust=adj)
        fit=u+predict_ridge(adj,pair,x)
        pred=v+predict_ridge(adj,hpair,h)
        calibrate(mod,y,fit)
        return mod,fit,pred

    a21,fit21,pred21=correction(xp,hp,'21')
    stats=mode_statistics(rows,training,pair,c,q-fit21,a21)

    def partial(method,code):
        mod=dict(a21,kind=code,slopes=mode_slopes(a21,stats,method))
        fit=predict_ridge(mod,pair,c)+predict_ridge(mod['adjust'],pair,xp)
        held=predict_ridge(mod,hpair,hx)+predict_ridge(mod['adjust'],hpair,hp)
        calibrate(mod,y,fit)
        return mod,fit,held

    a26,fit26,pred26=partial('independent','26')
    reference={'26':energy(a26,pred26)}
    by_chain={seq:count_chain(seq) for seq in sorted({rows[j][0] for j in training})}
    total=sum(by_chain.values())
    if audit:
        assert all(rows[j][0] not in by_chain for j in check)

    def conditioned(split,exclude):
        whole=score_table(total,split)
        subtract=(total,by_chain) if exclude else None
        x=table_features(rows,training,whole,subtract,split)
        h=table_features(rows,check,whole)
        adj=ridge(pair,x,q-fit26,offset,strength=2.)
        adj['offset']=[0.]*400
        mod=dict(a26,kind='29',context=adj,table=whole)
        fit=fit26+predict_ridge(adj,pair,x)
        held=pred26+predict_ridge(adj,hpair,h)
        calibrate(mod,y,fit)
        return mod,fit,held

    def evaluate(key,result):
        model,_,held=result
        reference[key]=energy(model,held)
        if not audit:
            print('Fit',key,flush=True)
            dump(args.out / key / 'model.json', model)
        serialized=json.loads(json.dumps(model,allow_nan=False))
        actual=np.array([estimate(serialized,*rows[j][:3]) for j in check])
        if not np.allclose(actual,reference[key],atol=2.e-11,rtol=0):
            raise RuntimeError('Export verification failed for '+key)
    evaluate('28',partial('chemistry','28'))
    evaluate('29',conditioned(True,True))
    if not audit:
        print('Full FIT parameters verified for both candidates.')
        return
    for name,fn in [('28_shift',lambda:partial('shifted','28')),
                    ('29_pool',lambda:conditioned(False,True)),
                    ('29_self',lambda:conditioned(True,False))]:
        model,_,held=fn()
        reference[name]=energy(model,held)
    summary = {'fold':args.fold, 'held_rows':int(len(hy)),
               'held_proteins':len(set(pid[check])),
               'held_clusters':len({rows[i][4] for i in check}),
               'cluster_rho':cluster_average(rows,check,hy,pid[check],reference),
               'paired_order':order_accuracy(pid[check], hpair, hy, reference),
               'matched':matched_errors(rows, check, hy, reference),
               'scores':{k: metrics(hy, p, pid[check]) for k, p in reference.items()}}
    dump(args.out / ('fold' + str(args.fold) + '.json'), summary)
    print('Completed grouped FIT audit fold', args.fold)


if __name__ == '__main__':
    main()
