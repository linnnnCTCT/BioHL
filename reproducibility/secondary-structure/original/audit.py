"""Post-freeze integrity and cross-split audit, with no labels or sequence printed."""
import collections as co,itertools,parasail,hashlib
from groups import choose,cath_map,seqbank,markers
from gold import checked,load_gold,root,meta,sign,canon,digest,new,stamp,json
def audit():
    d=checked();gold=load_gold()
    rows=choose();cath=cath_map(rows);bank=seqbank(rows)
    pf=co.defaultdict(set);ca=co.defaultdict(set)
    for x in rows:
        for ann in x['chains'].values():
            pf[x['acc']].update(t[1] for t in ann['pf'])
            ca[x['acc']].update(cath[t[1]][0] for t in ann['ca'])
    use={x['acc']:x for k in ('train','dev','test') for x in d[k]}
    assert len(use)==len(gold)==130 and set(gold)=={x['id'] for x in use.values()}
    assert all(len(gold[x['id']])==x['L'] and gold[x['id']].count('-')==x['L']-x['count'] for x in use.values())
    panel={x['id']:x['seq'] for x in d['test']}
    assert (root/'D-input.tsv').read_bytes()==''.join(i+'\t'+panel[i]+'\n' for i in d['panel']).encode()
    out={}
    for k,l in itertools.combinations(('train','dev','test'),2):
        stats=co.Counter(); gmax=0.;lmax=0; pairs=0; refmax=0.
        for x,y in itertools.product(d[k],d[l]):
            pairs+=1;a=x['acc'];b=y['acc']
            for axis,match in [('accession',a==b),('group',x['group']==y['group']),('pdb',x['p']==y['p']),
                ('pfam',bool(pf[a]&pf[b])),('cath',bool(ca[a]&ca[b])),('repeat9',bool(markers(bank[a])&markers(bank[b])))]:
                stats[axis]+=int(match)
            for u,v,ref in [(x['seq'],y['seq'],False),(bank[a],bank[b],True)]:
                # Recheck using a scan-based traceback kernel. Count all global columns.
                ga=parasail.nw_trace_scan_32(u,v,11,1,parasail.blosum62)
                assert not ga.saturated
                s=ga.traceback.comp;ident=s.count('|')/len(s)
                if not ref:gmax=max(gmax,ident)
                else:refmax=max(refmax,ident)
                sw=parasail.sw_stats_striped_32(u,v,11,1,parasail.blosum62)
                assert not sw.saturated
                score,n,m=sw.score,sw.length,sw.matches
                L=min(len(u),len(v));lmax=max(lmax,score)
                stats['homology']+=int(ident>=.25 or score>=75 or (n>=.7*L and m/n>=.25 and m>=.2*L) or (score>=55 and n>=40 and m/n>=.40))
        out[k+'_'+l]=dict(pairs=pairs,collisions=dict(stats),max_global_identity=round(gmax,6),max_reference_identity=round(refmax,6),max_sw=lmax)
        assert not sum(stats.values())
    result=dict(version='plant-ss3/1',at=stamp(),previous=digest(root/'gold-lock.json'),cohort=digest(root/'freeze.json'),pairs=out)
    print(json.dumps(out));new(root/'cross-lock.json',canon(sign(result)))
if __name__=='__main__':audit()
