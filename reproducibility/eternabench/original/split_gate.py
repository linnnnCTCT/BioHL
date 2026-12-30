"""Cross-round, template and similarity gate. Sampling sees no measurement, reference or error value."""
from custody import P,S,O,h,dump,put,check_sources
from rapidfuzz import process, distance
import numpy as np, hashlib, json, itertools
from collections import Counter,defaultdict

TAG='HL-EB-1M7/1/3f68978c357f1158d681df59ee7a9d5b9bd2a4f2'
def rank(label,*fields):
    return h(dump([TAG,label,*fields]))
def unique(rows):
    d={}
    for x in sorted(rows,key=lambda x:rank('rep',x['k'])):
        d.setdefault(x['core'],x)
    return list(d.values())
def pieces(z,n):
    for j in range(len(z)-n+1):yield z[j:j+n]
def key24(z):return hashlib.blake2b(z,digest_size=16).digest()
def ef_check(rows):
    flags=set();c={}
    # Only non-reversible membership sets from author-supplied chemical mapping train/holdout,
    # never features, scores, or mappings between other sequences and labels.
    for fn in sorted(S.glob('ChemMappingData_*.fasta')):
        hashes=set(); count=0
        for r in fn.read_bytes().split(b'>')[1:]:
            count+=1
            hashes.update(map(key24,pieces(b''.join(r.splitlines()[1:]).upper().replace(b'T',b'U'),24)))
        ids=[x['k'] for x in rows if any(key24(z) in hashes for z in pieces(x['core'].encode(),24))]
        c[fn.stem]=dict(entries=count,rows_with_24nt_overlap={s:sum(x['k'] in ids and x['split']==s for x in rows) for s in ('train','dev','test')})
        flags.update(ids)
    assert len(c)==2
    return flags,c
def similarities(left,right,field,antiparallel=False):
    a=[x[field].encode() for x in left]
    b=[x[field].encode() for x in right]
    if antiparallel:
        b=[z[::-1].translate(bytes.maketrans(b'ACGU',b'UGCA')) for z in b]
    return process.cdist(a,b,scorer=distance.Levenshtein.normalized_similarity,workers=3,dtype=np.float64)
def containment(left,right):
    # Compare each complete shorter core to every same-length contiguous window in the longer.
    # Group by lengths so all within-window distances are computed in a bounded matrix.
    best=np.zeros(len(left)); gl=defaultdict(list);gr=defaultdict(list)
    for j,x in enumerate(left):gl[len(x['core'])].append(j)
    for j,x in enumerate(right):gr[len(x['core'])].append(j)
    for m,ii in gl.items():
        for n,jj in gr.items():
            q=min(m,n)
            a=[v for i in ii for v in pieces(left[i]['core'].encode(),q)]
            b=[v for j in jj for v in pieces(right[j]['core'].encode(),q)]
            rb=[z[::-1].translate(bytes.maketrans(b'ACGU',b'UGCA')) for z in b]
            z=process.cdist(a,b+rb,scorer=distance.Levenshtein.normalized_similarity,workers=1,dtype=np.float64)
            best[ii]=np.maximum(best[ii],z.reshape(len(ii),-1).max(axis=1))
    return best
def barcode(x):
    end=x['pos'][-1]+1
    return x['seq'][end:end+18]
def conflict(left,right):
    tags={}
    info={}
    for name,cutoff,rc in [('shape',.85,False),('seq',.75,False),('core',.70,False),('core',.70,True)]:
        key=('antiparallel_' if rc else '')+name
        s=similarities(left,right,name,rc)
        info['max_'+key]=round(float(s.max()),7)
        tags[key]=set(np.flatnonzero((s>=cutoff-1.e-12).any(axis=1)).tolist())
    for name in ('r','id','i'):
        prior={x[name] for x in right}
        tags[name]={j for j,x in enumerate(left) if x[name] in prior}
    known={barcode(x) for x in right}
    tags['barcode']={j for j,x in enumerate(left) if barcode(x) in known}
    windows=containment(left,right)
    tags['window']=set(np.flatnonzero(windows>=.75-1.e-12).tolist())
    info['max_window']=round(float(windows.max()),7)
    lookup=set()
    for x in right:
        b=x['core'].encode()
        lookup.update(pieces(b,16))
        lookup.update(pieces(b[::-1].translate(bytes.maketrans(b'ACGU',b'UGCA')),16))
    tags['shared16']={i for i,x in enumerate(left) if any(k in lookup for k in pieces(x['core'].encode(),16))}
    bad=set().union(*tags.values())
    info['flagged']={k:len(v) for k,v in tags.items()}
    info['removed']=len(bad)
    return bad,info
def cohort():
    check_sources()
    # Strip all observations, errors, signal metrics and comparator predictions from the split process.
    keep=('k','i','r','seq','core','shape','pos','id','split')
    rows=[{k:x[k] for k in keep} for x in json.loads((P/'checked.json').read_text())]
    flags,ef=ef_check(rows)
    parts={}; audit=dict(ef_fasta=ef,flow={},post={})
    for s in ('test','dev','train'):
        src=[x for x in rows if x['split']==s]
        filt=[x for x in src if s!='test' or x['k'] not in flags]
        history=sum(parts.values(),[])
        bad,q=conflict(filt,history) if history else (set(),{})
        rem=[x for j,x in enumerate(filt) if j not in bad]
        u=unique(rem)
        # Projects with too few independent constructs do not support a within-project contrast.
        counts=Counter((x['r'],x['i'],x['shape']) for x in u)
        parts[s]=sorted([x for x in u if counts[x['r'],x['i'],x['shape']]>=4],key=lambda x:rank('order',x['k']))
        audit['flow'][s]=dict(candidates=len(src),excluded_ef_overlap=len(src)-len(filt),conflicts=q,duplicate_cores=len(rem)-len(u),under_four=len(u)-len(parts[s]))
    for a,b in itertools.combinations(parts,2):
        bad,detail=conflict(parts[a],parts[b])
        assert not bad
        audit['post'][a+'_'+b]=detail
    for s,items in parts.items():
        assert len({x['k'] for x in items})==len(items)
        assert s!='test' or not any(x['k'] in flags for x in items)
        audit['flow'][s].update(constructs=len(items),positions=sum(len(x['pos']) for x in items),
            rounds=len({x['r'] for x in items}),projects=len({x['i'] for x in items}),templates=len({x['shape'] for x in items}),
            lengths=[min(len(x['seq']) for x in items),max(len(x['seq']) for x in items)])
    return parts,audit
def blocks(r):
    return {8:'D1',9:'D1',12:'D2',16:'D3',13:'T1',14:'T1',15:'T1',18:'T2',19:'T3'}.get(r,'F'+str(r))
def make_panel(test):
    """8 disjoint pairs. Each pair has 6 interior positions matched on base; no label-based sampling."""
    grouped=defaultdict(list)
    for x in test:grouped[x['r'],x['i'],x['shape']].append(x)
    choices=defaultdict(list)
    for (r,i,shape),g in grouped.items():
        for a,b in itertools.combinations(g,2):
            assert a['pos']==b['pos']
            if distance.Levenshtein.normalized_similarity(a['core'],b['core'])>=.7-1.e-12:continue
            common=[j for j in a['pos'] if a['seq'][j]==b['seq'][j]]
            if len(common)>=6:
                choices[r].append((a,b,common))
    rounds={x['r'] for x in test}
    assert set(choices)==rounds
    used=set(); seen=set(); usedshape=set();selected=[]
    # Guarantee a pair per physical round. Give priority to new projects, then new targets.
    order=sorted(rounds,key=lambda r:rank('round',r))
    for j in range(8):
        valid=[]
        for r in ([order[j]] if j<len(order) else order):
            for a,b,z in choices[r]:
                if a['k'] in used or b['k'] in used or a['i'] in seen:continue
                valid.append((a['shape'] in usedshape,rank('pair',a['k'],b['k']),a,b,z))
        assert valid
        _,_,a,b,z=min(valid,key=lambda w:w[:2])
        pos=[min(z[t*len(z)//6:(t+1)*len(z)//6],key=lambda j:rank('site',a['k'],b['k'],j)) for t in range(6)]
        assert len(set(pos))==6
        selected.append((a,b,pos))
        used.update([a['k'],b['k']]);seen.add(a['i']);usedshape.add(a['shape'])
    blind=sorted([x for a,b,z in selected for x in (a,b)],key=lambda x:rank('blind',x['k']))
    mapping={x['k']:'Q%02d'%i for i,x in enumerate(blind,1)}
    panel=[dict(keys=[a['k'],b['k']],ids=[mapping[a['k']],mapping[b['k']]],pos=z,block=blocks(a['r'])) for a,b,z in selected]
    ix={k:z['pos'] for z in panel for k in z['keys']}
    packet=[dict(id=mapping[x['k']],s=x['seq'],sites=[p+1 for p in ix[x['k']]]) for x in blind]
    assert len(blind)==len(used)==16
    return panel,packet,dict(pairs=len(panel),constructs=len(blind),sites=6*len(blind),projects=len(seen),templates=len(usedshape),rounds=len(rounds),blocks=len(set(x['block'] for x in panel)))
if __name__=='__main__':
    parts,audit=cohort()
    panel,packet,audit['panel']=make_panel(parts['test'])
    print(dump(audit))
    print({s:Counter(x['r'] for x in part) for s,part in parts.items()})
    for s,part in parts.items():
        audit['flow'][s]['blocks']=len(set(blocks(x['r']) for x in part))
    audit['membership_sha256']=put(P/'membership.json',{s:[x['k'] for x in part] for s,part in parts.items()})
    audit['panel_map_sha256']=put(P/'panel_map.json',panel)
    audit['packet_sha256']=put(P/'d_panel.json',packet)
    put(O/'allocation.json',audit)
