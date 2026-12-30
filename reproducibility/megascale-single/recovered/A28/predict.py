"""MS1-v1 A28–A29. Evaluate the supplied single-substitution measurements only."""
import argparse
import csv
from functools import lru_cache
import json
import math
from pathlib import Path


# Fixed, hand-chosen scales for the twenty amino acids, not external features.
# hydrophobicity, alpha tendency, extended-strand tendency, charge, bulk
PROPS = {
    "A": ( .16,  .85, -.18,  .0,  .89),
    "C": ( .54, -.30,  .38,  .0, 1.09),
    "D": (-.70, -.17, -.56, -1., 1.11),
    "E": (-.65,  .72, -.40, -1., 1.38),
    "F": ( .98,  .05,  .58,  .0, 1.90),
    "G": (-.18, -.97, -.65,  .0,  .60),
    "H": (-.10,  .01,  .08, .15, 1.53),
    "I": (1.00, -.07,  .90,  .0, 1.67),
    "K": (-.78,  .45, -.26,  1., 1.69),
    "L": ( .93,  .58,  .16,  .0, 1.67),
    "M": ( .69,  .55,  .10,  .0, 1.63),
    "N": (-.51, -.36, -.30,  .0, 1.14),
    "P": (-.32,-1.50,-1.12,  .0, 1.13),
    "Q": (-.46,  .48, -.07,  .0, 1.44),
    "R": (-.60,  .28, -.04,  1., 1.73),
    "S": (-.33, -.28, -.06,  .0,  .89),
    "T": (-.04, -.37,  .58,  .0, 1.16),
    "V": ( .85, -.26, 1.00,  .0, 1.40),
    "W": ( .92,  .07,  .45,  .0, 2.28),
    "Y": ( .55, -.20,  .59,  .0, 1.94),
}
AA = tuple(PROPS)
INDEX = {a: i for i, a in enumerate(AA)}
PROP = tuple(PROPS[a] + (float(a == 'G'), float(a == 'P'), float(a in 'FWY'),
                         float(a in 'IVT'), float(a in 'DENQSTHY')) for a in AA)


def read_records(source):
    """Validate the two provided sequences without creating variants."""
    seen = set()
    required = {'id', 'wt_seq', 'mut_seq', 'pos', 'wt', 'mut'}
    with source.open('r', encoding='utf-8-sig', newline='') as fh:
        rows = csv.DictReader(fh)
        if not required.issubset(rows.fieldnames or []):
            raise ValueError('Missing measurement columns')
        for r in rows:
            ident = r['id']
            if not ident or ident in seen:
                raise ValueError('Empty or duplicate input ID')
            seen.add(ident)
            seq, alt, site = r['wt_seq'], r['mut_seq'], int(r['pos']) - 1
            w, m = r['wt'], r['mut']
            if not (0 <= site < len(seq) == len(alt) and w != m and m in INDEX
                    and w == seq[site] and m == alt[site] and set(seq) <= INDEX.keys()
                    and seq[:site] == alt[:site] and seq[site+1:] == alt[site+1:]):
                raise ValueError('Inconsistent measured substitution')
            yield r, seq, site, 20 * INDEX[w] + INDEX[m]


@lru_cache(maxsize=1024)
def chain(seq):
    p = tuple(PROP[INDEX[a]] for a in seq)
    n = len(p)
    moments = [n / 50, *(sum(v[k] for v in p) / n for k in (0, 1, 2, 3, 5, 6)),
               sum(abs(v[3]) for v in p) / n]
    for lag in (1, 2, 3, 4):
        moments.append(sum(v[0] * u[0] for v, u in zip(p, p[lag:])) / max(1, n - lag))
    return p, tuple(moments)


@lru_cache(maxsize=32768)
def context(seq, site):
    """WT context. All windows and phase projections exclude the central residue."""
    p, global_values = chain(seq)
    n = len(p)
    a, b = site, n - 1 - site
    x = [*global_values, math.exp(-a / 2), math.exp(-b / 2),
         math.exp(-min(a, b) / 6), min(a, b) / n]
    near = {j - site: p[j] for j in range(max(0, site - 8), min(n, site + 9))
            if j != site}
    zero = (0.,) * len(PROP[0])
    for offset in (-1, 1, -2, 2):
        u = near.get(offset, zero)
        x.extend(u[k] for k in (0, 1, 2, 3, 5, 6, 8))
    for lo, hi in ((-5, -3), (3, 5), (-8, -6), (6, 8)):
        seg = [v for k, v in near.items() if lo <= k <= hi]
        x.extend(sum(v[j] for v in seg) / 3 for j in (0, 1, 2, 3))
    for rad in (2, 4, 7):
        local = [v for k, v in near.items() if abs(k) <= rad]
        x.extend(sum(v[j] for v in local) / max(1, len(local)) for j in (0, 1, 2, 3, 5, 6))
        x.append(sum(abs(v[3]) for v in local) / max(1, len(local)))
    # Fixed phase windows for projected same-side packing and charge.
    for rad, angle in ((4, 100.), (7, 100.), (4, 180.)):
        theta = math.radians(angle)
        items = [(k, v) for k, v in near.items() if abs(k) <= rad]
        cos_proj = sum(v[0] * math.cos(k * theta) for k, v in items) / (2 * rad)
        sin_proj = sum(v[0] * math.sin(k * theta) for k, v in items) / (2 * rad)
        charge = sum(v[3] * math.cos(k * theta) for k, v in items) / (2 * rad)
        tendency = sum(v[1 if angle == 100. else 2] for _, v in items) / (2 * rad)
        x.extend((cos_proj, math.hypot(cos_proj, sin_proj), charge,
                  cos_proj * tendency, cos_proj * abs(cos_proj)))
    return tuple(x)


def pair_features(pair):
    w, m = divmod(pair, 20)
    a, b = PROP[w], PROP[m]
    delta = tuple(b[j] - a[j] for j in (0, 3, 4))
    return (*a, *b, *delta, *map(abs, delta))


def normalized(v):
    z = sum(v)
    return tuple(x / z for x in v)


@lru_cache(maxsize=4)
def duration_chain(duration):
    """Augment a phase by its age, merging ages at or above the minimum run."""
    edges, index, initial = [[(0,.72)]], [0], [.54]
    for age_limit, phases, prior, start, step, end, phase_base in (
            (duration[0],18,.30,.16,5,.12,1), (duration[1],2,.16,.12,1,.21,19)):
        base = len(index)
        hazard = 1./(1./end-age_limit+1.) if age_limit > 1 else end
        edges[0].extend((base+f,start/phases) for f in range(phases))
        for age in range(age_limit):
            last = age+1==age_limit
            for f in range(phases):
                close = hazard if last else 0.
                j = base+min(age+1,age_limit-1)*phases+(f+step)%phases
                edges.append([(0,close),(j,1.-close)])
                index.append(phase_base+f)
                initial.append(prior/phases*((1.-age*end) if last else end))
    return edges,index,tuple(initial)


def collapse(weights, index):
    if len(index)==21:
        return weights
    out = [0.]*21
    for i,x in zip(index,weights):
        out[i] += x
    return out


COS = tuple(math.cos(i*math.pi/9) for i in range(18))
SIN = tuple(math.sin(i*math.pi/9) for i in range(18))


def emission(res, oriented):
    hydro, hel, ext, _, _, gly, pro = res[:7]
    hp = hydro if oriented else 0.
    coil = math.exp(-.35*(hel+ext) + .40*(gly+pro) - .09*hydro)
    alpha = .85*hel - .26 - .35*(gly+pro)
    strand = .93*ext - .33 - .20*(gly+pro)
    return (coil, *(math.exp(alpha+1.20*hp*d) for d in COS),
            math.exp(strand+.93*hp), math.exp(strand-.93*hp))


def moment(p, oriented):
    h, e = sum(p[1:19]), p[19]+p[20]
    hc = sum(c*x for c, x in zip(COS, p[1:19])) if oriented else 0.
    hs = sum(s*x for s, x in zip(SIN, p[1:19])) if oriented else 0.
    ec = p[19]-p[20] if oriented else 0.
    return h, e, hc, ec, math.hypot(hc, hs), abs(ec)


@lru_cache(maxsize=1024)
def chain_messages(seq, oriented=True, duration=(1,1)):
    """Fixed chain potential on the observed WT. Integrate over all state paths."""
    p, _ = chain(seq)
    edges_all,index,initial = duration_chain(duration)
    local = []
    for res in p:
        vals = emission(res,oriented)
        local.append([vals[j] for j in index])
    prefix = [initial]
    for v in local[:-1]:
        next_state = [0.] * len(index)
        for i, edges in enumerate(edges_all):
            for j, prob in edges:
                next_state[j] += prefix[-1][i] * v[i] * prob
        prefix.append(normalized(next_state))
    suffix = [(1.,)*len(index)] * len(p)
    for k in range(len(p)-2, -1, -1):
        suffix[k] = normalized([sum(w * local[k+1][j] * suffix[k+1][j] for j, w in edges)
                                for edges in edges_all])
    return p, local, prefix, suffix


@lru_cache(maxsize=1024)
def soft_chain(seq, oriented=True, duration=(1,1)):
    _, index, _ = duration_chain(duration)
    p, local, prefix, suffix = chain_messages(seq, oriented, duration)
    stats = []
    for k, v in enumerate(local):
        cavity = normalized([a*b for a, b in zip(prefix[k], suffix[k])])
        post = normalized([a*b for a, b in zip(cavity, v)])
        stats.append((*moment(collapse(post,index), oriented), *moment(collapse(cavity,index), oriented)))
    extra = []
    for k, u in enumerate(stats):
        h, e, hc, ec = u[:4]
        left = stats[k-1] if k > 0 else (0., 0.)
        right = stats[k+1] if k+1 < len(p) else (0., 0.)
        qh = sum(p[j][3] for j in (k-4, k-3, k+3, k+4) if 0 <= j < len(p))
        qe = sum(p[j][3] for j in (k-2, k+2) if 0 <= j < len(p))
        extra.append((*u, h-left[0], h-right[0], e-left[1], e-right[1],
                      h*e, h*(1.-h-e), e*(1.-h-e), hc+ec, h*qh, e*qe))
    return tuple(extra)


@lru_cache(maxsize=1024)
def segment_data(seq, duration=(1,1)):
    """Sum contributions of neighbors along uninterrupted regular segments."""
    edges_all, index, _ = duration_chain(duration)
    p, local, prefix, suffix = chain_messages(seq,True,duration)
    n = len(p)
    result = [[0.]*24 for _ in p]
    path = {}
    # Conditional continuation given the current state and the fixed WT observations.
    conditional = []
    for k in range(1,n):
        z = [a*b for a,b in zip(local[k],suffix[k])]
        probs = [0.]
        for leave, stay in edges_all[1:]:
            kept = stay[1]*z[stay[0]]
            probs.append(kept/(kept+leave[1]*z[leave[0]]))
        conditional.append(probs)
    for i in range(n):
        weight = normalized([a*b*c for a,b,c in zip(prefix[i],local[i],suffix[i])])
        for j in range(i+1, min(n,i+9)):
            dist = j-i
            through = [0.]*len(index)
            for k in range(1,len(index)):
                through[edges_all[k][1][0]] += weight[k]*conditional[j-1][k]
            weight = through
            cut = 1+18*duration[0]
            prob = sum(weight[1:cut]),sum(weight[cut:])
            if dist<=6:
                h,e=prob
                assert min(h,e)>=0. and h+e<=1.+1.e-12
                path[i,j]=(h,e,1.-(h+e))
            for mode, theta in enumerate((100.,180.)):
                phase = math.cos(math.radians(theta*dist))
                for a,b,side in ((i,j,1),(j,i,0)):
                    offset = 12*mode+6*side
                    hyd, _, _, charge, bulk, _, _, _, branch = p[b][:9]
                    contribution = (1., hyd, hyd*phase, charge*phase,
                                    (bulk-1.4)*phase, branch*phase)
                    for dim, v in enumerate(contribution):
                        result[a][offset+dim] += prob[mode]*v
    return tuple(tuple(x) for x in result),path


def shared(seq, site, duration=(1,1)):
    return context(seq,site) + soft_chain(seq,True,duration)[site] + segment_data(seq,duration)[0][site]


@lru_cache(maxsize=65536)
def cavity_weights(seq,site,oriented):
    _,_,prefix,suffix=chain_messages(seq,oriented,(1,1))
    return normalized([x*y for x,y in zip(prefix[site],suffix[site])])


@lru_cache(maxsize=40)
def weights(aa,oriented):
    return emission(PROP[aa],oriented)


def posterior(cavity,aa,oriented):
    x=[a*b for a,b in zip(cavity,weights(aa,oriented))]
    return normalized(x), math.log(sum(x))


def paired_representation(seq,site,pair,oriented=True):
    """Exactly update the central marginal for the supplied and checked MUT."""
    prior=cavity_weights(seq,site,oriented)
    wt,mut=divmod(pair,20)
    p,lp=posterior(prior,wt,oriented)
    q,lq=posterior(prior,mut,oriented)
    tv=kl_p=kl_q=js=entropy=0.
    for a,b in zip(p,q):
        la,lb,lm=math.log(a),math.log(b),math.log(.5*(a+b))
        tv+=.5*abs(a-b)
        kl_p+=a*(la-lb)
        kl_q+=b*(lb-la)
        js+=.5*(a*(la-lm)+b*(lb-lm))
        entropy+=a*la-b*lb
    delta=tuple(a-b for a,b in zip(moment(p,oriented),moment(q,oriented)))
    return (lp-lq,abs(lp-lq),tv,kl_p,kl_q,js,entropy,abs(entropy),*delta,*map(abs,delta))


def raw(model,x,pair):
    return model['offset'][pair]+sum(b*(v-mu)/s for b,v,mu,s in
        zip(model['slopes'][pair],x,model['mu'],model['sd'],strict=True))


def directional(seq,site,pair,table):
    """WT path weights are fixed when comparing the two measured center residues."""
    w,m=divmod(pair,20)
    paths=segment_data(seq,(1,1))[1]
    result=[]
    for k,t in enumerate(table,1):
        for sign in (-1,1):
            j=site+sign*k
            if j<0 or j>=len(seq):
                result.extend((0.,0.,0.))
                continue
            neighbor=INDEX[seq[j]]
            prob=paths[min(j,site),max(j,site)] if len(t)==3 else (1.,)
            a=b=0.
            for p,tab in zip(prob,t,strict=True):
                if sign<0:
                    a+=p*tab[neighbor][w]
                    b+=p*tab[neighbor][m]
                else:
                    a+=p*tab[w][neighbor]
                    b+=p*tab[m][neighbor]
            result.extend((a,a-b,abs(a-b)))
    return tuple(result)


def estimate(model, seq, site, pair):
    u=raw(model,shared(seq,site),pair)
    extra=paired_representation(seq,site,pair)
    u+=raw(model['adjust'],extra,pair)
    if model['kind']=='29':
        u+=raw(model['context'],directional(seq,site,pair,model['table']),pair)
    elif model['kind']!='28':
        raise ValueError('Unrecognized parameter file')
    return model['a']+model['b']*math.exp(model['gamma']*u)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    if args.input.resolve() == args.output.resolve():
        raise ValueError('Input and output must differ')
    model = json.loads(Path(__file__).with_name('model.json').read_text(encoding='utf8'))
    with args.output.open('w', encoding='utf-8', newline='') as dst:
        writer = csv.writer(dst, lineterminator='\n')
        writer.writerow(['id', 'ddg'])
        for row, seq, site, pair in read_records(args.input):
            y = estimate(model, seq, site, pair)
            if not math.isfinite(y):
                raise ArithmeticError('Non-finite prediction')
            writer.writerow((row['id'], format(y, '.12g')))


if __name__ == '__main__':
    main()
