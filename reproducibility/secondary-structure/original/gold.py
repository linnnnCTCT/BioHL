"""Local-only coordinate-derived DSSP and aggregate validation. No item-level stdout."""
from freeze import *
from inspect_native import fields,inspect_record,seqbank,choose
import mdtraj as md,numpy as np,gemmi
from Bio.SeqUtils import seq3
MAP={'H':'H','G':'H','I':'H','B':'E','E':'E','T':'C','S':'C',' ':'C'}
def assign(x,g):
    top=md.Topology()
    ix,edges,coords,mask=g['ix'],g['edges'],g['coords'],g['mask']
    assert len(ix)==len(coords)==x['covered'] and len(mask)==x['L'] and mask.sum()==x['count']
    assert np.isin(np.where(mask)[0],ix).all()
    for j,k in zip(edges,edges[1:]):
        chain=top.add_chain()
        for i in ix[j:k]:
            r=top.add_residue(seq3(x['seq'][i]).upper(),chain,resSeq=int(i+1))
            for atom in ('N','CA','C','O'):top.add_atom(atom,md.element.get_by_symbol(atom[0]),r)
    tr=md.Trajectory(coords.reshape(1,-1,3).astype(np.float32)/10.0,top)
    raw=md.compute_dssp(tr,simplified=False)[0].tolist()
    assert set(raw)<=set(MAP) and len(raw)==len(ix)
    labels=[MAP[v] for v in raw]
    assert labels==md.compute_dssp(tr,simplified=True)[0].tolist()
    gold=np.full(x['L'],'-',dtype='<U1')
    gold[ix]=labels
    gold[~mask]='-'
    assert set(gold[mask])<=set('HEC')
    return ''.join(gold)
def deposit(x):
    path=root/'cif'/(x['p']+'.cif.gz')
    assert digest(path)==x['sha']
    b=gemmi.cif.read(str(path)).sole_block();N=x['L'];ref=np.full(N,'C',dtype='<U1')
    observed=0
    for cat,letter in [('struct_conf','H'),('struct_sheet_range','E')]:
        names='beg_label_asym_id end_label_asym_id beg_label_seq_id end_label_seq_id'
        if letter=='H':names+=' conf_type_id'
        for t1,t2,v,w,*kind in fields(b,cat,names):
            if t1!=x['asym'] or t2!=x['asym'] or not v or not w:continue
            if kind and not kind[0].startswith('HELX'):continue
            a=max(0,int(v)-x['first']);bnd=min(N,int(w)-x['first']+1)
            if a<bnd:ref[a:bnd]=letter;observed+=1
    return ''.join(ref) if observed else None
def build():
    os.umask(0o077)
    data=checked()
    rows=data['train']+data['dev']+data['test']
    candidates=choose();idx={i['p']:i for i in candidates};bank=seqbank(candidates)
    matrix=np.zeros((3,3),int);n=0;gold={};scored=0;total=0;breaks=0
    for x in rows:
        clean=inspect_record(idx[x['p']],bank,write=False)
        assert all(canon(x[k])==canon(v) for k,v in clean.items())
        with np.load(root/'geo'/(x['p']+'.npz'),allow_pickle=False) as geo:
            q=assign(x,geo)
        r=deposit(x)
        gold[x['id']]=q
        scored+=len(q)-q.count('-')
        total+=x['covered'];breaks+=x['breaks']>0
        if r:
            n+=1
            for t,z in zip(q,r):
                if t!='-':matrix['HEC'.index(t),'HEC'.index(z)]+=1
    a=matrix.trace()/matrix.sum()
    stats=dict(n=len(rows),mapped=int(total),scored=int(scored),with_breaks=breaks,range_chains=n,range_sites=int(matrix.sum()),agreement=round(float(a),7),q3_map_mismatches=0,scored_missing=0)
    print('coordinate audit',json.dumps(stats),flush=True)
    assert a>=.84 and n>=.95*len(rows) and len(gold)==130 and scored==33779
    payload=canon(gold)
    new(root/'gold.json',payload)
    record=sign(dict(version='plant-ss3/1',step='derived-gold',at=stamp(),source=digest(root/'freeze.json'),gold_sha256=sha(payload),audit=stats,implementation=digest(Path('gold.py'))))
    new(root/'gold-lock.json',canon(record));print('gold receipt',digest(root/'gold-lock.json'))
def load_gold():
    record=verify(json.loads((root/'gold-lock.json').read_text()),pub(signer()))
    assert record['source']==digest(root/'freeze.json') and record['gold_sha256']==digest(root/'gold.json')
    assert record['implementation']==digest(Path('gold.py'))
    return json.loads((root/'gold.json').read_text())
if __name__=='__main__':build()
