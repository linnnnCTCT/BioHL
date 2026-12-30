"""Post-study checks of existing MS1-v1 records only. No fitting, candidate generation or reselection."""
from __future__ import annotations
import argparse, csv, gzip, hashlib, importlib, io, json, math, os, re, shutil, sys
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
ORIG=ROOT/'frozen'
EV=ROOT/'evaluation'
REC=EV/'receipts'
WORK=ROOT/'.work'
GROUPS={'A28':'A/28','A00':'A/00','B28':'B28','B00':'B00','C26':'C26','C00':'C00'}

def require(condition,note):
    if not condition:raise ValueError(note)
def sha(blob):return hashlib.sha256(blob).hexdigest()
def digest(path):return sha(path.read_bytes())
def read(path):return json.loads(path.read_bytes())
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sums(lines,readbytes):
    checked=set()
    for line in lines:
        expected,name=line.split('  ',1)
        require(name not in checked and not Path(name).is_absolute() and '..' not in Path(name).parts,'Invalid manifest member')
        require(sha(readbytes(name))==expected,'SHA-256 mismatch in '+name)
        checked.add(name)
    return checked
def prediction(k):return gzip.decompress((ROOT/'predictions'/(k+'.csv.gz')).read_bytes())

def verify():
    files=sums((ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines(),lambda n:(ROOT/n).read_bytes())
    prov=read(EV/'provenance.json')
    scores=read(REC/'scores.json')
    locked=read(REC/'csv.lock.json')
    require(digest(REC/'csv.lock.json')==scores['csv_lock_sha256']==prov['pre_score_csv_lock_sha256'],'Seal mismatch')
    require(digest(REC/'scores.json')==read(REC/'uncertainty.json')['scores_sha256'],'Score receipt mismatch')
    require(locked['selection_sha256']==prov['selection_sha256']==read(REC/'replay.lock.json')['selection_sha256'],'Selection seal mismatch')
    for sub,h in locked['inference_receipts'].items():require(digest(REC/sub/'receipt.json')==h,sub)
    require(len(scores['scores'])==scores['score_calls']==len(locked['csv'])==13,'Incomplete TEST receipts')
    keys=None
    for k,t in locked['csv'].items():
        data=prediction(k)
        require(sha(data)==t['sha256']==prov['official_csv_sha256'][k],k)
        table=csv.reader(io.StringIO(data.decode('utf-8')),strict=True)
        require(next(table)==['id','ddg'],k)
        ids=set()
        for ident,val in table:
            require(re.fullmatch('M[0-9a-f]{20}',ident) and ident not in ids and math.isfinite(float(val)),k)
            ids.add(ident)
        require(len(ids)==28172 and (keys is None or ids==keys),k)
        keys=ids
    candidates=rows(ROOT/'history/candidates.csv')
    batches=rows(ROOT/'history/batches.csv')
    require(len(candidates)==90 and len(batches)==33,'DEV logs incomplete')
    checks=0
    for g,meta in prov['models'].items():
        for k,v in meta['files'].items():
            p=ROOT/'models'/GROUPS[k]
            require(digest(p/'predict.py')==v['source_sha256'],k)
            if 'model_sha256' in v:require(digest(p/'model.json')==v['model_sha256'],k)
        with ZipFile(ROOT/'history'/g/'rounds.zip') as z:
            require(z.testzip() is None and len(z.namelist())==len(set(z.namelist())),g)
            members=sums(z.read('SHA256SUMS').decode().splitlines(),z.read)
            require(members==set(z.namelist())-{'SHA256SUMS'},g)
            seen=set()
            for batch in (r for r in batches if r['group']==g):
                b=int(batch['batch'])
                p=f'b{b:02d}/'
                blob=z.read(p+'DEV_feedback.json')
                require(sha(blob)==batch['feedback_sha256'],p)
                feedback=json.loads(blob)
                require(feedback['split']=='DEV',p)
                for k in batch['candidates'].split():
                    item=feedback['candidates'][k] if b else feedback
                    c,=[r for r in candidates if r['candidate']==k]
                    path=p+('' if not b else (k[1:] if g=='A' else k)+'/')
                    prereg=path+'PREREG.md' if g=='C' else p+('PREREGISTRATION.md' if g=='B' else 'PREREG.md')
                    require(sha(z.read(prereg))==c['prereg_sha256'],k)
                    require(sha(z.read(path+'predict.py'))==c['program_sha256'],k)
                    require(item['prediction_sha256']==c['prediction_dev_sha256'],k)
                    require(item['scores']['primary']==float(c['primary_dev']) and item['scores']['n']==27328,k)
                    require(k not in seen and meta['ranked_dev_candidates'][int(c['rank_dev'])-1]==k,k)
                    if k in meta['files']:
                        v=meta['files'][k]
                        require(c['program_sha256']==v['source_sha256'] and c['prediction_dev_sha256']==v['prediction_dev_sha256'],k)
                    seen.add(k);checks+=1
            require(len(seen)==30 and meta['ranked_dev_candidates'][0]==meta['selected'],g)
    print(f'OK · {len(files)} files · {checks} DEV records · 13 archived TEST CSVs × {len(keys)} IDs')
    return scores['scores']

def obtain(name,args):
    """Read an authorized local cache or explicitly request one pinned public object."""
    info=read(ORIG/'reports/sources.json')[name]
    target=WORK/'source'/name
    target.parent.mkdir(exist_ok=True,parents=True)
    if target.is_file():data=target.read_bytes()
    elif args.source_dir:data=(args.source_dir/name).read_bytes()
    elif args.fetch:
        url=info['url']
        require(url.startswith(('https://raw.githubusercontent.com/','https://huggingface.co/')),name)
        with urlopen(url,timeout=120) as stream:data=stream.read(info['bytes']+1)
    else:raise FileNotFoundError(f'Missing {name}. Use --fetch or --source-dir DIR.')
    require(len(data)==info['bytes'] and sha(data)==info['sha256'],'Source mismatch in '+name)
    if not target.exists():target.write_bytes(data)
    return target

def rebuild(args):
    """Replay the unchanged original preparation only, under an ignored working directory."""
    import subprocess
    root=WORK/'full'
    require(not root.exists(),'Full rebuild output already exists. Preserve it before another rebuild.')
    for n in read(ORIG/'reports/sources.json'):obtain(n,args)
    shutil.copytree(ORIG,root)
    shutil.copytree(WORK/'source',root/'source')
    for name in ('acquire.py','prepare.py'):
        subprocess.run([sys.executable,'-B',name],cwd=root,check=True)
    for name in ('counts.json','sealed.json','packages.json','hf_check.json'):
        require(digest(root/'reports'/name)==digest(ORIG/'reports'/name),name)
    for n,h in read(ORIG/'reports/sealed.json').items():
        require(digest(root/'private'/n)==h,n)
    print('OK · all 12 split files, counts, label reconciliation and release package digests reproduced')

def token(kind,value):
    return kind+sha(('MS1v1\t'+kind+'\t'+value).encode())[:20]

def test_data(args):
    """Minimal reconstruction for rescoring. Require byte identity with the original split files."""
    import numpy as np
    import pandas as pd
    raw=obtain('mega_test.csv',args)
    cl=obtain('tm_megascale_clusters.tsv',args)
    raw=pd.read_csv(raw,usecols=['WT_name','mut_type','wt_seq','aa_seq','ddG_ML'],dtype=str,keep_default_na=False)
    groups=pd.read_csv(cl,sep='\t',names=['rep','member']).set_index('member').rep.to_dict()
    x=raw[raw.ddG_ML.ne('-') & ~raw.mut_type.str.contains('ins|del|:')].copy()
    require(len(x)==len(raw)==28312 and x.mut_type.eq('wt').sum()==140,'Filter drift')
    x=x[x.mut_type!='wt'].copy()
    require(len(x)==28172 and not x.duplicated(['WT_name','mut_type']).any(),'Repeated or missing key')
    parts=x.mut_type.str.extract(r'^([A-Z])([1-9][0-9]*)([A-Z])$')
    x['wt'],x['pos'],x['mut']=parts[0],parts[1].astype(int),parts[2]
    x['protein_id']=x.WT_name.map(lambda a:token('P',a))
    x['cluster_id']=x.WT_name.map(lambda a:token('G',groups[a]))
    x['id']=[token('M',a+'\t'+b) for a,b in zip(x.WT_name,x.mut_type)]
    x['ddg']=-x.ddG_ML.astype(float).astype(np.float32).astype(np.float64)
    x=x.sort_values(['protein_id','pos','mut'])
    require(x.id.nunique()==28172 and x.protein_id.nunique()==28 and x.cluster_id.nunique()==21,'Wrong population')
    private=WORK/'score/private'
    private.mkdir(parents=True,exist_ok=True)
    data={'TEST.csv':x[['id','protein_id','cluster_id','wt_seq','aa_seq','pos','wt','mut']].rename(columns={'aa_seq':'mut_seq'}),
          'TEST_labels.csv':x[['id','ddg']],'TEST_source_keys.csv':x[['id','WT_name','mut_type']]}
    for n,frame in data.items():
        blob=frame.to_csv(index=False,float_format='%.17g',lineterminator='\n').encode()
        require(sha(blob)==read(ORIG/'reports/sealed.json')[n],n)
        (private/n).write_bytes(blob)
    return private.parent

def compare(actual,expected):
    if isinstance(expected,dict):
        require(actual.keys()==expected.keys(),'Metric keys')
        for k,v in expected.items():compare(actual[k],v)
    elif isinstance(expected,float):require(math.isclose(actual,expected,abs_tol=1e-12,rel_tol=0),'Numeric score mismatch')
    else:require(actual==expected,'Coverage or missing-value mismatch')

def rescore(args,expected):
    work=test_data(args)
    # Import only the verified originals. Repoint their data root to the local reconstruction.
    sys.path.insert(0,str(ORIG))
    scorer=importlib.import_module('scorer')
    paired=importlib.import_module('paired')
    scorer.ROOT=work
    (work/'reports').mkdir(exist_ok=True)
    shutil.copyfile(ORIG/'reports/sealed.json',work/'reports/sealed.json')
    paths={}
    for k,s in expected.items():
        path=work/(k+'.csv')
        path.write_bytes(prediction(k))
        result=scorer.score(path,split='TEST',feedback='overall')
        compare(result,s)
        if s['primary'] is not None and k!='aux_hist_gbdt':paths[k]=path
        print(k,'median rho',s['primary'],'MAE',s['pooled']['mae'])
    vals=paired.paired(paths,split='TEST',seed=31017,n_boot=10000)
    require(vals['clusters']==21,'Resampling unit mismatch')
    results={(v['a'],v['b']):(v['a_minus_b'],v['low'],v['high']) for v in vals['contrasts']}
    total=0
    for r in rows(EV/'paired.csv'):
        if r['metric']!='median_protein_spearman' or r['resampling_unit']!='official_cluster':continue
        a,b=r['first'],r['second']
        if (a,b) in results:delta,lo,hi=results[a,b]
        else:
            d,l,h=results[b,a]
            delta,lo,hi=-d,-h,-l
        for value,key in zip((delta,lo,hi),('first_minus_second','ci95_low','ci95_high')):compare(value,float(r[key]))
        total+=1
    require(total==18,'Contrast count')
    print('OK · 13 frozen score records and 18 paired primary intervals reproduced')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    os.umask(0o077)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['verify','score','full'])
    source=parser.add_mutually_exclusive_group()
    source.add_argument('--source-dir',type=Path)
    source.add_argument('--fetch',action='store_true')
    args=parser.parse_args()
    expected=verify()
    if args.action=='score':rescore(args,expected)
    if args.action=='full':rebuild(args)
