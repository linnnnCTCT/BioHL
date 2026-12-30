"""Construct v1 only from the verified measured records. Local custodian only."""
from pathlib import Path
import hashlib,json,pickle,re,zipfile,io,itertools
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from acquire import verify
from verify_hf import hf_load

SRC,PRIV,REP,OUT=map(Path,['source','private','reports','release'])
AA='ACDEFGHIKLMNPQRSTVWY'
RES=dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),AA))
SPLITS={'FIT':('train',216919,1188,239,123),'DEV':('val',27481,153,31,18),'TEST':('test',28312,140,28,21)}
def digest(b):return hashlib.sha256(b).hexdigest()
def token(kind,value):return kind+digest(('MS1v1\t'+kind+'\t'+value).encode())[:20]
def hashed_set(keys):return digest(('\n'.join(sorted(keys))+'\n').encode())
def dump(p,data):p.write_text(json.dumps(data,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False)+'\n')
class SplitReader(pickle.Unpickler):
    def find_class(self,module,name):
        return {('numpy.core.multiarray','_reconstruct'):np._core.multiarray._reconstruct,
                ('numpy','ndarray'):np.ndarray,('numpy','dtype'):np.dtype}[module,name]

def extract(pdb,pid,seq):
    atoms=('N','CA','C','O')
    by_pos={}
    for l in pdb.splitlines():
        atom=l[12:16].strip()
        if not l.startswith('ATOM  ') or atom not in atoms: continue
        i=int(l[22:26])
        assert l[21]=='A' and l[26]==' ' and 1<=i<=len(seq) and RES[l[17:20]]==seq[i-1]
        assert (i,atom) not in by_pos
        coords=[float(l[j:j+8]) for j in (30,38,46)]
        assert np.isfinite(coords).all()
        by_pos[i,atom]=coords
    assert len(by_pos)==len(seq)*4
    return [[pid,i]+[x for a in atoms for x in by_pos[i,a]] for i in range(1,len(seq)+1)]

def archive(path,files):
    # Fixed member set and timestamps. No ambient directories or inherited xattrs.
    with zipfile.ZipFile(path,'w') as z:
        for name,b in sorted(files.items()):
            info=zipfile.ZipInfo(name,(2026,1,1,0,0,0))
            info.external_attr=0o100644<<16
            z.writestr(info,b,compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None and sorted(z.namelist())==sorted(files)
        for name in files: assert z.read(name)==files[name]
    return dict(bytes=path.stat().st_size,sha256=digest(path.read_bytes()),members={n:digest(b) for n,b in files.items()})

def main():
    if not __debug__:raise RuntimeError('Validation requires enabled assertions')
    for folder in (PRIV,REP,OUT):folder.mkdir(exist_ok=True)
    verify()
    hf=hf_load()
    dump(REP/'hf_check.json',hf)
    pk=SRC/'tm_mega_splits.pkl'
    assert digest(pk.read_bytes())=='9e06230fe8febd8f07f8fab374f153328d4bdde20b78de15ead93b39e61ca1eb'
    with pk.open('rb') as f: split=SplitReader(f).load()
    t=pd.read_csv(SRC/'tm_megascale_clusters.tsv',sep='\t',names=['rep','member'])
    assert len(t)==t.member.nunique()==298 and t.rep.nunique()==162
    group=dict(zip(t.member,t.rep))
    af={r['name']:r['pdb'] for r in pq.read_table(SRC/'af.parquet').to_pylist()}
    assert len(af)==862
    overlap=pd.read_csv(SRC/'tm_megascale_vs_fireprot_homologues.m8',sep='\t',header=None)
    excluded=set(overlap.iloc[:,0])|set(overlap.iloc[:,1])
    audit={}; seen={}; full=[]; sealed={}
    for name,(k,n,nwt,npro,ncl) in SPLITS.items():
        cols=['WT_name','mut_type','aa_seq','wt_seq','ddG_ML']
        if k!='train':cols+=['dG_ML']
        raw=pd.read_csv(SRC/f'mega_{k}.csv',usecols=cols,keep_default_na=False,dtype=str)
        assert len(raw)==n
        x=raw.loc[raw.ddG_ML.ne('-') & ~raw.mut_type.str.contains('ins|del|:')].copy()
        assert len(x)==n
        wts=x.loc[x.mut_type=='wt']
        assert len(wts)==nwt and wts.WT_name.nunique()==npro and (wts.wt_seq==wts.aa_seq).all()
        assert x.groupby('WT_name').wt_seq.nunique().max()==1
        x=x.loc[x.mut_type!='wt'].copy()
        assert x.WT_name.nunique()==npro and len(x)==n-nwt==hf[k]['unique']
        assert set(x.WT_name)==set(split[k]) and not x.duplicated(['WT_name','mut_type']).any()
        assert x.wt_seq.nunique()==npro
        assert (x.aa_seq.str.fullmatch('['+AA+']+')).all() and x.wt_seq.str.fullmatch('['+AA+']+').all()
        parts=x.mut_type.str.extract(r'^([A-Z])([1-9][0-9]*)([A-Z])$')
        assert parts.notna().all().all()
        x['wt'],x['pos'],x['mut']=parts[0],parts[1].astype(int),parts[2]
        for w,m,i,a,b in x[['wt_seq','aa_seq','pos','wt','mut']].itertuples(index=False,name=None):
            assert 1<=i<=len(w)==len(m) and a!=b and w[i-1]==a and m[i-1]==b
            assert w[:i-1]==m[:i-1] and w[i:]==m[i:]
        # Identical to float -> torch.float32 -> minus, promoted for downstream reductions.
        orig=x.ddG_ML.astype(float)
        x['ddg']=-orig.astype(np.float32).astype(np.float64)
        assert np.isfinite(x.ddg).all()
        if 'dG_ML' in x:
            implied=(x.dG_ML.astype(float)-orig).groupby(x.WT_name)
            assert (implied.max()-implied.min()).max()<1e-10
        x['protein_id']=x.WT_name.map(lambda n:token('P',n))
        x['cluster_id']=x.WT_name.map(lambda n:token('G',group[n]))
        x['id']=[token('M',a+'\t'+b) for a,b in zip(x.WT_name,x.mut_type)]
        x=x.sort_values(['protein_id','pos','mut'])
        assert x.id.is_unique and x.protein_id.nunique()==npro and x.cluster_id.nunique()==ncl
        feats=x[['id','protein_id','cluster_id','wt_seq','aa_seq','pos','wt','mut']].rename(columns={'aa_seq':'mut_seq'})
        labels=x[['id','ddg']]
        feats.to_csv(PRIV/f'{name}.csv',index=False)
        labels.to_csv(PRIV/f'{name}_labels.csv',index=False,float_format='%.17g')
        x[['id','WT_name','mut_type']].to_csv(PRIV/f'{name}_source_keys.csv',index=False)
        geom=[]
        for wt,pid,seq in x[['WT_name','protein_id','wt_seq']].drop_duplicates().itertuples(index=False,name=None):
            geom.extend(extract(af[wt.replace('|',':')],pid,seq))
        coordcols=['protein_id','pos']+[a+'_'+b for a in ('N','CA','C','O') for b in 'xyz']
        pd.DataFrame(geom,columns=coordcols).to_csv(PRIV/f'{name}_backbone.csv',index=False,float_format='%.3f')
        keys=[a+'\t'+b for a,b in zip(x.WT_name,x.mut_type)]
        full.extend(name+'\t'+q for q in keys)
        seen[name]=dict(proteins=set(x.WT_name),clusters=set(x.cluster_id),sequences=set(x.wt_seq)|set(x.aa_seq),ids=set(x.id))
        audit[name]=dict(official_rows=n,wt_excluded=nwt,substitutions=len(x),proteins=npro,clusters=ncl,af_matches=npro,
            unique_mutant_sequences=x.aa_seq.nunique(),wt_length=[int(x.wt_seq.str.len().min()),int(x.wt_seq.str.len().max())],
            repeated_keys=0,fireprot_overlap_ids=len(set(x.WT_name)&excluded),protein_sha256=hashed_set(set(x.WT_name)),
            keys_sha256=hashed_set(keys),labels_sha256=digest((PRIV/f'{name}_labels.csv').read_bytes()))
        for suffix in ('.csv','_labels.csv','_backbone.csv','_source_keys.csv'):
            f=PRIV/(name+suffix)
            sealed[f.name]=digest(f.read_bytes())
    checks={}
    for a,b in itertools.combinations(seen,2):
        checks[a+'_'+b]={key:len(seen[a][key]&seen[b][key]) for key in seen[a]}
        assert not any(checks[a+'_'+b].values())
    dump(REP/'counts.json',dict(by_split=audit,intersections=checks,split_sha256=digest(pk.read_bytes()),
        cluster_sha256=digest((SRC/'tm_megascale_clusters.tsv').read_bytes()),combined_keys_sha256=hashed_set(full)))
    dump(REP/'sealed.json',sealed)
    common={'NOTICE.md':Path('NOTICE.md').read_bytes()}
    packages={'MS1_v1_sequences.zip':(['FIT.csv','DEV.csv'],'AUTHOR.md'),
              'MS1_v1_A_FIT_labels.zip':(['FIT_labels.csv'],None),
              'MS1_v1_WT_auxiliary.zip':(['FIT_backbone.csv','DEV_backbone.csv'],None)}
    report={}
    for out,(names,extra) in packages.items():
        data={n:(PRIV/n).read_bytes() for n in names}
        if extra:data[extra]=Path(extra).read_bytes()
        report[out]=archive(OUT/out,{**data,**common})
    dump(REP/'packages.json',report)
    print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
