"""Quality control and geometry extraction without computing Q3 labels."""
from collect import *
import gemmi, numpy as np
from Bio import SeqIO
def validate(ok,tag):
    if not ok:raise ValueError(tag)
def seqbank(rows):
    approved={x['acc'] for x in rows}
    prot={}
    for t in SPEC:
      with gzip.open(reference(t),'rt') as data:
        for rec in SeqIO.parse(data,'fasta'):
            acc=rec.id.split('|')[1]
            if acc in approved and rec.id.startswith('sp|') and ' OX='+t+' ' in rec.description:
                prot[acc]=str(rec.seq)
    return prot
def fields(b,cat,keys):
    d=b.get_mmcif_category('_'+cat+'.')
    if not d:return []
    return list(zip(*[d[k] for k in keys.split()]))
def inspect_record(x,prot,write=True):
    p=x['p'];c=x['chain'];acc=x['acc'];path=root/'cif'/(p+'.cif.gz')
    validate(path.exists(),'absent')
    b=gemmi.cif.read(str(path)).sole_block()
    validate(b.name.lower()==p and list(b.find_values('_exptl.method')) in [["'X-RAY DIFFRACTION'"],['"X-RAY DIFFRACTION"']],'xray')
    validate(acc in prot,'non_reviewed')
    ent=fields(b,'entity_poly','entity_id type pdbx_strand_id pdbx_seq_one_letter_code')
    validate(len(ent)==1 and ent[0][1]=='polypeptide(L)' and c in ent[0][2].split(','),'polymer')
    eid,_,_,s=ent[0]
    tax=fields(b,'entity_src_gen','entity_id pdbx_gene_src_ncbi_taxonomy_id')+fields(b,'entity_src_nat','entity_id pdbx_ncbi_taxonomy_id')
    validate(set(tax)=={(eid,x['tax'])} and not b.get_mmcif_category('_pdbx_entity_src_syn.'),'source')
    title=' '.join(str(v) for k in ['_struct.title','_struct_keywords.pdbx_keywords','_struct_keywords.text','_entity.pdbx_description'] for v in b.find_values(k))
    validate(not re.search(r'\b(?:toxins?|toxicity|allergen|cytotoxic|pathogen\w*|resistance|antimicrobial|effector|virulence|viral|virus|antibio\w*|immunity|defense|infection|herbicide|pesticide|fungicide|glucosinolate|insecticide|apoptosis)\b',title,re.I),'function')
    q=fields(b,'refine','ls_d_res_high ls_R_factor_R_free')
    validate(len(q)==1 and all(q[0]),'quality_missing')
    res,rf=map(float,q[0]);validate(0<res<=2.5 and .1<=rf<=.30,'quality')
    s=''.join(s.split()).upper();a,bend,lo,hi=x['span'];n=bend-a+1;native=s[a-1:bend]
    validate(len(native)==n and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',native) and native==prot[acc][lo-1:hi],'non_native')
    refs=fields(b,'struct_ref_seq','pdbx_strand_id pdbx_db_accession seq_align_beg seq_align_end db_align_beg db_align_end')
    validate(any(c==ch and z==acc and tuple(v)==tuple(map(str,x['span'])) for ch,z,*v in refs),'ref_discrepancy')
    # Do not use crystal neighbours as predictive features. Retain a single chain.
    st=gemmi.make_structure_from_block(b);validate(len(st)==1,'models')
    points={};asym=set()
    for ch in st[0]:
        if ch.name!=c:continue
        for r in ch:
            if r.label_seq is None or not a<=r.label_seq<=bend:continue
            l=r.label_seq-a;asym.add(r.subchain)
            validate(gemmi.find_tabulated_residue(r.name).one_letter_code==native[l],'residue_mismatch')
            if r.het_flag!='A':continue
            atoms={}
            for atom in r:
                if atom.name not in ('N','CA','C','O') or atom.occ<.5 or atom.altloc not in ('\x00','A'):continue
                validate(atom.name not in atoms,'dup_atom')
                atoms[atom.name]=[atom.pos.x,atom.pos.y,atom.pos.z]
            if len(atoms)==4:
                validate(l not in points,'dup_residue')
                points[l]=[atoms[k] for k in ('N','CA','C','O')]
    validate(len(asym)==1,'asym')
    ix=sorted(points)
    validate(len(ix)>=.90*n,'coverage')
    coords=np.array([points[i] for i in ix],dtype=np.float64)
    validate(np.isfinite(coords).all(),'coords')
    dist=np.linalg.norm(coords[1:,0]-coords[:-1,2],axis=1)
    cuts=np.flatnonzero((np.diff(ix)!=1)|(dist<1.1)|(dist>1.65))+1
    edges=[0]+cuts.tolist()+[len(ix)]
    mask=np.zeros(n,bool)
    for j,k in zip(edges,edges[1:]):
        first=ix[j];last=ix[k-1]
        if first>0:first+=4
        if last<n-1:last-=4
        if last>=first:mask[first:last+1]=True
    validate(sum(mask)>=.80*n and sum(mask)>=55,'scorable')
    rev=fields(b,'pdbx_audit_revision_history','major_revision minor_revision revision_date')
    validate(len(rev)>0,'revision')
    if write:np.savez_compressed(root/'geo'/(p+'.npz'),ix=ix,coords=coords,edges=edges,mask=mask)
    return dict(p=p,tax=x['tax'],acc=acc,chain=c,asym=next(iter(asym)),first=a,seq=native,L=n,covered=len(ix),count=int(sum(mask)),breaks=len(cuts),res=res,rfree=rf,revision=rev[-1],sha=digest(path))
def prepare():
    os.umask(0o077);(root/'geo').mkdir(exist_ok=True)
    rows=choose();prot=seqbank(rows)
    out=[];counts=co.Counter();fails={}
    for x in rows:
        try:record=inspect_record(x,prot)
        except ValueError as e:
            code=str(e)
            if not re.fullmatch('[a-z_]+',code):raise RuntimeError('unclassified parse error') from None
            counts[code]+=1;fails[x['p']]=code
        else:out.append(record)
    (root/'qc.json').write_text(json.dumps(out));(root/'excluded.json').write_text(json.dumps(fails))
    print('QC',len(out),'accessions',len(set(x['acc'] for x in out)),dict(counts))
if __name__=='__main__':prepare()
