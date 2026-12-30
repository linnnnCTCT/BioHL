"""Build whole-protein homology groups. Residue labels are unavailable to this process."""
from collect import *
from inspect_native import seqbank
import parasail, itertools
def cath_map(rows):
    did={e[1] for x in rows for d in x['chains'].values() for e in d['ca']}
    assert digest(meta/'cath.txt')=='2f87544bb8844ff37ad1d9348dfe0a23a7c9e4837e0d207733935148e088cc81'
    vals={}
    with (meta/'cath.txt').open() as data:
        for line in data:
            if line[:7] in did:
                f=line.split()
                vals[f[0]]=('.'.join(f[1:5]),int(f[10]))
    assert len(vals)==len(did)
    return vals
def markers(s):
    return {s[i:i+9] for i in range(len(s)-8)}
def sw(s,t):
    a=parasail.sw_stats_striped_16(s,t,11,1,parasail.blosum62)
    if a.saturated:a=parasail.sw_stats_striped_32(s,t,11,1,parasail.blosum62)
    assert not a.saturated and a.length>0
    return a.score,a.length,a.matches
def align_link(s,t):
    score,n,m=sw(s,t); length=min(len(s),len(t))
    g=parasail.nw_trace_striped_16(s,t,11,1,parasail.blosum62)
    assert not g.saturated
    comp=g.traceback.comp
    assert len(comp)>=max(len(s),len(t))
    return (score>=75 or comp.count("|")/len(comp)>=.25 or
            (n>=.70*length and m/n>=.25 and m>=.20*length) or
            (score>=55 and n>=40 and m/n>=.40))
def construct():
    source=choose();idx={x['p']:x for x in source};cath=cath_map(source)
    allfam=co.defaultdict(set)
    for x in source:
        for d in x['chains'].values():
            allfam[x['acc']].update('PF:'+e[1] for e in d['pf'])
            allfam[x['acc']].update('CA:'+cath[e[1]][0] for e in d['ca'])
    best={};attrition=co.Counter()
    for rec in json.load(open(root/'qc.json')):
        x=idx[rec['p']];d=x['chains'][x['chain']]
        domains=[cath[e[1]] for e in d['ca']]
        cov=sum(n for _,n in domains)/rec['L']
        if not .8<=cov<=1.1:
            attrition['domain_coverage']+=1;continue
        cls={h[0] for h,n in domains}
        if not cls.issubset({'1','2','3'}):
            attrition['class']+=1;continue
        rec['class']='A' if cls=={'1'} else 'B' if cls=={'2'} else 'M'
        rec['length_bin']='S' if rec['L']<150 else 'M' if rec['L']<300 else 'L'
        acc=rec['acc']
        # Choose maximal number of scorable native positions, then resolution, Rfree, accession order.
        rank=(-rec['count'],rec['res'],rec['rfree'],rec['p'])
        if acc not in best or rank<best[acc][0]:best[acc]=(rank,rec)
    valid={k:x for k,(_,x) in best.items()}
    prot=seqbank(source)
    # Reference proteins plus every alternative annotated domain carried by the same accession.
    genes=sorted(valid)
    parent={k:k for k in genes}
    motifs={k:markers(prot[k]) for k in genes}
    def find(k):
        while parent[k]!=k:k=parent[k]
        return k
    edges=[]
    for a,b in itertools.combinations(genes,2):
        reasons=[]
        if allfam[a]&allfam[b]:reasons.append('family')
        if motifs[a]&motifs[b]:reasons.append('identical9')
        if align_link(valid[a]['seq'],valid[b]['seq']):reasons.append('domain_sw')
        if align_link(prot[a],prot[b]):reasons.append('reference_sw')
        if reasons:
            edges.append([a,b,reasons]);parent[find(a)]=find(b)
    comps=co.defaultdict(list)
    for k in genes:comps[find(k)].append(valid[k])
    print('eligibility',len(valid),dict(attrition),'groups',len(comps),'size',dict(co.Counter(map(len,comps.values()))),'edges',dict(co.Counter(r for a,b,rs in edges for r in rs)))
    print('strata',dict(co.Counter(i['class']+i['length_bin'] for i in valid.values())))
    print('sources',dict(co.Counter(i['tax'] for i in valid.values())))
    return list(comps.values()),edges
if __name__=='__main__':
    groups,edges=construct()
    (root/'groups.json').write_text(json.dumps(groups));(root/'edges.json').write_text(json.dumps(edges))
