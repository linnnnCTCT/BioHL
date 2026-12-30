"""Private measurement and metadata gate for archived model-only 1M7 experiments."""
from pathlib import Path
from collections import Counter,defaultdict
import csv, json, math, re, zipfile, hashlib, itertools
import numpy as np
P=Path('private')
S=P/'source'
O=Path('public')
def h(x):
    return hashlib.sha256(x.encode() if isinstance(x,str) else x).hexdigest()
def dump(x):
    return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False,ensure_ascii=False)
def put(path,obj):
    b=dump(obj).encode('utf8')+b'\n'
    path.write_bytes(b)
    return h(b)
def read_zip(pattern):
    # The original member names include ../ and absolute paths. Never extract them.
    f,=S.glob(pattern)
    with zipfile.ZipFile(f) as z:
        info,=z.infolist()
        assert info.file_size<300_000_000
        return json.load(z.open(info))
def check_sources():
    for x in csv.DictReader(open(O/'sources.csv')):
        b=(S/Path(x['path']).name).read_bytes()
        assert len(b)==int(x['size']) and h(b)==x['sha256']
        assert hashlib.sha1(b'blob %d\0'%len(b)+b).hexdigest()==x['git_sha1']
# Explicit indices, 0 based excluding header, in checksum-locked project table.
# Only project series about synthetic loop geometries and model pairing puzzles.
# No natural, functional, ligand, expression or disease series. No ambiguous R06, R07 or R10-11.
ALLOW={
 1:[96,98,106,112,120],4:[133,134],
 5:[146,147,148,149,150,152,155,161,164,165,167,168,169,170],
 8:[214,221,222,223],9:[230,238,244,249,250],12:[316,317],
 13:[337,347],14:[353,354,355,360,361,373],15:[374],
 16:[395,396,397,399,412,413],18:[472,473,474,475,476],19:[490,491,492]}
SPLIT={r:('train' if r in (1,4,5) else 'dev' if r in (8,9,12,16) else 'test') for r in ALLOW}
RISK=re.compile(r'(?i)ribozyme|aptamer|trna|mirna|mrna|rrna|\bhiv|virus|viral|sars|influenza|\bflu\b|covid|vaccine|infectious|fmn|riboswitch|switch|disease|drug|protein|translation|bacteria|phage|toxin|tobramycin|mrsa|dengue|ebola|tuberculosis|polio|plasmid|yeast|vector|degradation|\bgene\b|genome|viroid|ribosome|replication|therap(?:y|eutic)|pathogen|antibiotic|malaria|rnaase|nuclease|b12|tetracycline|cftr|interferon|cancer|pseudouridine|zyme|crispr|cas9|silenc|aptazyme|dicer|\bSAM\b|\bTAR\b|hepatitis|\bRRE\b|\bE\.?\s*coli|ribosomal|ligase|sensor|receptor|toxic|infect|coding|tetanus|mycobact|clostrid|botulin|anthra|mouse|human|animal|plant|Escherichia|plague|resistan|promoter|peptide|chloramphenicol|influen|pb2|avian|polio|cov[-_ ]?2|pharma|pathog|immun|ligand|messenger|pseudovirus')
def allow_map():
    c=list(csv.DictReader(open(S/'SuppTable_project_details.csv')))
    amap={}
    for r,idx in ALLOW.items():
        for i in idx:
            p=c[i]; assert p['Dataset']==f'Round {r:02d}' and not RISK.search(p['project_name'])
            amap[(p['Dataset'],p['project_name'])]=(r,i)
    return amap
def raw_lookup(file,projects):
    """Map only preselected positive-list metadata, then parse measurements for those records."""
    ann={}; vals={}; errs={}
    with file.open() as f:
        for line in f:
            if line.startswith('ANNOTATION_DATA:'):
                fields=line.rstrip('\r\n').split('\t')
                names={a.split(':',2)[1]:a.split(':',2)[2] for a in fields[1:] if a.startswith('MAPseq:')}
                if names.get('project_name') not in projects or RISK.search(names.get('design_name','')): continue
                a=dict(s.split(':',1) for s in fields[1:] if ':' in s and not s.startswith('MAPseq:'))
                k=int(fields[0].split(':')[1])
                assert k not in ann
                ann[k]=(names,a)
            elif line.startswith('REACTIVITY:') or line.startswith('REACTIVITY_ERROR:'):
                key=line.split(None,1)[0]
                k=int(key.split(':')[1])
                if k in ann:
                    store=errs if key.startswith('REACTIVITY_ERROR:') else vals
                    assert k not in store
                    store[k]=list(map(float,line.split()[1:]))
            elif line.startswith('SEQPOS'):
                pos=[int(x[1:])-1 for x in line.split()[1:]]
            elif line.startswith('OFFSET'):
                assert int(line.split()[1])==0
            elif line.startswith('ANNOTATION\t'):
                tokens=line.split()
                assert {'modifier:1M7','temperature:24C','processing:backgroundSubtraction','processing:normalization:GAGUA','chemical:MgCl2:10mM','chemical:HEPES:50mM(pH8.0)'}<=set(tokens)
    assert len(pos)==len(set(pos)) and pos==list(range(len(pos)))
    bykey=defaultdict(list)
    for k,(names,a) in ann.items():
        key=(names['project_name'],names['ID'],a['sequence'].replace('.',''))
        bykey[key].append((k,a,vals[k],errs[k],pos))
    return bykey
def verify():
    check_sources()
    amap=allow_map()
    f=read_zip('*_Filtered_10*.zip'); t=read_zip('*_Test60Filt_*.zip')
    keys=('sequence','Dataset','ID','filename','project_name','seqpos','structure','reactivity','errors','modifier','processing','chemical','temperature','signal_to_noise')
    rows=[]; stats=Counter(); raw={}
    for k,p in f['project_name'].items():
        if (f['Dataset'][k],p) not in amap:continue
        r,i=amap[(f['Dataset'][k],p)]
        stats['whitelist']+=1
        if RISK.search(str(f['design_name'][k])): stats['excluded_ambiguous_name']+=1;continue
        if SPLIT[r]=='test' and k not in t['Dataset']:stats['test_not_author_test60']+=1;continue
        if k in t['Dataset']:assert all(f[col][k]==t[col][k] for col in keys),('test60',r,i)
        stats['in_author_test60']+=int(k in t['Dataset'])
        assert f['passed_CDHIT_filter'][k] and f['modifier'][k]==['1M7'] and f['temperature'][k]==['24C']
        assert sorted(f['chemical'][k])==sorted(['MgCl2:10mM','HEPES:50mM(pH8.0)'])
        file=Path(f['filename'][k]).name
        assert file.startswith(f'ETERNA_R{68+r:02d}_')
        if file not in raw:raw[file]=raw_lookup(S/file,{q for (d,q),(rr,j) in amap.items() if rr==r})
        seq=f['sequence'][k];st=f['structure'][k];ID=f['ID'][k]
        assert re.fullmatch('[ACGU]+',seq) and 70<=len(seq)<=110 and len(seq)==len(st)
        cand=raw[file].get((p,ID,seq),[])
        if len(cand)!=1:
            stats['ambiguous_raw']+=1;continue
        j,a,y,err,pos=cand[0]
        assert pos==f['seqpos'][k] and len(y)==len(pos)==len(err)
        assert a['structure']==st and a['signal_to_noise']==f['signal_to_noise'][k]
        assert np.allclose(y,f['reactivity'][k],rtol=0,atol=5.01e-11) and np.allclose(err,f['errors'][k],rtol=0,atol=5.01e-11)
        stats['raw_rows_verified']+=1
        stats['raw_entries_compared_each_vector']+=len(y)
        stats['raw_length_gt_sequence']+=int(len(y)>len(seq))
        stats['past_end_entries']+=max(0,len(y)-len(seq))
        tail=20 if r==5 else 21
        assert st.endswith('('*7+'.'*4+')'*7+'.'*tail)
        end=len(seq)-tail-18
        ix=list(range(5,end))
        assert all(pos[z]==z for z in ix)
        sn=float(a['signal_to_noise'].split(':')[-1])
        if not math.isfinite(sn) or sn<1: stats['low_snr_rows']+=1;continue
        yy=[y[z] for z in ix];ee=[err[z] for z in ix]
        stats['interior_total']+=len(ix)
        stats['interior_invalid']+=sum(not math.isfinite(v) or not math.isfinite(e) or e<=0 or v<=-900 for v,e in zip(yy,ee))
        stats['interior_nonpositive']+=sum(v<=0 for v in yy)
        stats['interior_zero_error']+=sum(e==0 for e in ee)
        stats['interior_zero_both']+=sum(v==0==e for v,e in zip(yy,ee))
        if any(not math.isfinite(v) or not math.isfinite(e) or e<=0 or v<=-900 for v,e in zip(yy,ee)):
            stats['incomplete_vectors']+=1; continue
        rows.append(dict(k=k,r=r,i=i,j=j,split=SPLIT[r],seq=seq,core=seq[5:end],shape=st[5:end],pos=ix,y=yy,err=ee,id=ID,sn=sn))
    # Authenticate authors' archived outputs only, never pass them to the rule author.
    for name in ['eternafold_B','vienna_2']:
        m=read_zip('CM_'+name+'.json.zip')
        for x in rows:
            k=x['k']
            assert all(f[col][k]==m[col][k] for col in keys),('model_join',name,x['r'],x['i'])
            scores=m['p_'+name][k]
            assert len(scores)==min(len(x['seq']),len(f['seqpos'][k]))
            x[name]=[scores[z] for z in x['pos']]
            stats[name+'_invalid']+=sum(v is None or not math.isfinite(v) for v in x[name])
        del m
    print('gate',dict(stats))
    print('rounds',sorted(Counter(x['r'] for x in rows).items()))
    print('sets',Counter(x['split'] for x in rows))
    assert stats['ambiguous_raw']==0 and stats['raw_rows_verified']>0
    return rows,dict(stats)
if __name__=='__main__':
    rows,stats=verify()
    put(P/'checked.json',rows)
    put(P/'checks.json',stats)
