"""Custodian-only controls. Signed packets, bounded feedback and normalized failure logs."""
from gold import *
from score import parse_direct,evaluate,paired,summary,single
from collections import Counter
import re,worker,subprocess,sys,tempfile,datetime as dt
import fcntl,contextlib
MILESTONES=(1,3,6,10,15,20,30)
RUN=root/'rounds'
MAX_TIME=dt.datetime(2026,12,29,23,58,tzinfo=dt.timezone.utc)
LOCK_TIME=dt.datetime(2026,12,29,23,30,tzinfo=dt.timezone.utc)
def require(q,code):
    if not q:raise ValueError(code)
@contextlib.contextmanager
def exclusive():
    os.umask(0o077);RUN.mkdir(exist_ok=True)
    with (RUN/'mutex').open('ab') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        require(dt.datetime.now(dt.timezone.utc)<MAX_TIME,'window closed')
        yield
def log(kind,**payload):
    prev=digest(root/'cross-lock.json');old=sorted(RUN.glob('event-*.json'))
    for i,path in enumerate(old):
        env=json.loads(path.read_bytes());record=verify(env,pub(signer()))
        require(record['index']==i and record['previous']==prev,'ledger')
        prev=digest(path)
    record=dict(index=len(old),at=stamp(),previous=prev,kind=kind,**payload)
    path=RUN/('event-%03d.json'%len(old));new(path,canon(sign(record)))
    return digest(path)
def predict_one(src,seq):
    command=[sys.executable,'-I','-S',str(Path('worker.py').resolve())]
    box=RUN/'empty';box.mkdir(exist_ok=True,parents=True)
    try:
        r=subprocess.run(command,input=canon([src,seq]),cwd=box,stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL,env={},timeout=5,check=False,close_fds=True)
    except subprocess.TimeoutExpired:raise ValueError('worker_timeout') from None
    require(r.returncode==0 and len(r.stdout)==len(seq) and set(r.stdout)<=set(b'HEC'),'worker_contract')
    return r.stdout.decode('ascii')
def syntax(src):
    try:worker.check(src)
    except Exception:raise ValueError('syntax') from None
def candidate(path,stage,prior=None,author=None):
    raw=path.read_bytes();require(0<len(raw)<=32000,'size')
    env=json.loads(raw);require(canon(env)==raw,'canonical')
    body=verify(env,author or env['public'])
    require(set(body)=={'procedure','role','stage','previous','code','note'},'fields')
    require(body['procedure']=='ss3-v1' and body['role']=='E' and type(body['stage']) is int and body['stage']==stage and body['previous']==prior,'round')
    require(type(body['note']) is str and 0<len(body['note'].encode())<=1800,'note')
    syntax(body['code']);return body,env['public']
def examples(rows,ys,ps,stage,used):
    order=['HE','HC','EH','EC','CH','CE'];order=order[stage%6:]+order[:stage%6]
    pool=[];alts={v:[] for v in order}
    for x in rows:
        k=x['id']
        for j,(y,z) in enumerate(zip(ys[k],ps[k])):
            if y=='-' or y==z or any(i==k and abs(j-w)<=16 for i,w in used):continue
            v=(tag(f'counter/{stage}/{k}/{j}'),k,j,x['group'],y,z,x['seq'])
            pool.append(v);alts[y+z].append(v)
    selected=[];groups=set();locations=[]
    for batch in [alts[k] for k in order]+[pool,pool]:
        for _,k,j,g,y,z,s in sorted(batch):
            if g in groups:continue
            left=max(0,j-8);right=min(len(s),j+9)
            selected.append(dict(native_context=s[left:right],center_1based=j-left+1,actual=y,predicted=z))
            groups.add(g);locations.append([k,j]);break
    # If an error type is absent, continue in the global fixed order up to the cap.
    for _,k,j,g,y,z,s in sorted(pool):
        if len(selected)>=8:break
        if g in groups:continue
        left=max(0,j-8);right=min(len(s),j+9)
        selected.append(dict(native_context=s[left:right],center_1based=j-left+1,actual=y,predicted=z))
        groups.add(g);locations.append([k,j])
    require(len(selected)<=8,'exposure')
    return selected,locations
def dev_packet(rows,ys,preds,stage,used,author,code_hash,source_hash):
    ex,loc=examples(rows,ys,preds,stage,used)
    total=summary([single(x,ys,preds) for x in rows])
    data={k:total[k] for k in ['residue_q3','protein_q3','residue_f1','protein_f1','class_f1','bias_HEC','confusion_HEC_by_HEC_invalid']}
    body=dict(role='E',kind='DEV',stage=stage,author=author,source=source_hash,code_sha256=code_hash,
              aggregates=data,examples=ex,exposure=dict(counterexamples=len(ex),truth_labels=len(ex),context_residues=sum(len(e['native_context']) for e in ex),
              example_json_bytes=len(canon(ex)),aggregate_json_bytes=len(canon(data))))
    raw=canon(sign(body))
    return raw,loc,body['exposure']
def pathof(stage,ext):return RUN/('E-%02d.'%stage+ext)
def locked(name):
    path=RUN/(name+'.json')
    return verify(json.loads(path.read_bytes()),pub(signer()))
def blobs(path):
    return dict(bytes=path.stat().st_size,sha256=digest(path))
def authorize_e(path,stage,review_digest):
    require(not (RUN/'final-lock.json').exists() and not (RUN/'stopped').exists(),'already_final')
    require(dt.datetime.now(dt.timezone.utc)<LOCK_TIME and stage in range(31),'round_window')
    require(not pathof(stage,'receipt').exists() and not pathof(stage,'accepted').exists(),'replay')
    prior=digest(pathof(stage-1,'receipt')) if stage else None
    author=json.loads(pathof(0,'accepted').read_text())['public'] if stage else None
    if stage:
        require(pathof(stage-1,'delivered').exists(),'missing_delivery_receipt')
        prior_packet=verify(json.loads(pathof(stage-1,'receipt').read_text()),pub(signer()))
        require(prior_packet['stage']==stage-1 and prior_packet['author']==author,'prior_binding')
    body,pk=candidate(path,stage,prior,author)
    require(all(body['code']!=json.loads(pathof(j,'accepted').read_text())['body']['code'] for j in range(stage)),'duplicate_source')
    require(digest(path)==review_digest,'human_mechanism_review_required')
    src=body['code'];d=checked()
    # Fixed unlabeled TRAIN probes, fresh workers. Only the custodian sees a pass/fail code.
    for x in (min(d['train'],key=lambda r:r['L']),max(d['train'],key=lambda r:r['L'])):
        require(predict_one(src,x['seq'])==predict_one(src,x['seq']),'determinism')
    new(pathof(stage,'accepted'),path.read_bytes())
    h=log('E-frozen',stage=stage,author=pk,packet=blobs(path),program=sha(src.encode()),review=review_digest)
    targets=d['dev']+(d['test'] if stage==0 else [])
    preds={x['id']:predict_one(src,x['seq']) for x in targets}
    new(pathof(stage,'pred'),canon(preds))
    ys=load_gold()
    report=dict(dev=evaluate(d['dev'],ys,preds),source=h)
    if stage==0:report['test']=evaluate(d['test'],ys,preds)
    new(pathof(stage,'sealed'),canon(sign(report)))
    used=sum([json.loads(pathof(j,'locations').read_text()) for j in range(stage)],[])
    if stage==30:
        # Last milestone has no further learning or disclosures.
        log('E-terminal',stage=stage,scored=blobs(pathof(stage,'sealed')),examples=0,bytes=0)
        return dict(stage=stage,terminal=True)
    packet,locations,exposure=dev_packet(d['dev'],ys,preds,stage,used,pk,sha(src.encode()),review_digest)
    new(pathof(stage,'locations'),canon(locations));new(pathof(stage,'receipt'),packet)
    record=blobs(pathof(stage,'receipt'))
    log('DEV-prepared',stage=stage,scored=blobs(pathof(stage,'sealed')),outbox=record,**exposure)
    return dict(stage=stage,**record,**exposure)
def panel(d):
    idx={x['id']:x for x in d['test']}
    return [idx[k] for k in d['panel']]
def receive_direct(path):
    require(not (RUN/'D.raw').exists() and not (RUN/'final-lock.json').exists(),'one_direct_attempt_only')
    require(dt.datetime.now(dt.timezone.utc)<LOCK_TIME,'window')
    d=checked();raw=path.read_bytes();new(RUN/'D.raw',raw);p=panel(d)
    log('D-frozen',submitted=blobs(path),input=blobs(root/'D-input.tsv'),records=len(p),feedback_bytes=0)
    z=parse_direct(raw,p);new(RUN/'D.pred',canon(z))
    new(RUN/'D.sealed',canon(sign(evaluate(p,load_gold(),z))))
    log('D-sealed',report=blobs(RUN/'D.sealed'),feedback_bytes=0)
    return dict(accepted_digest=sha(raw),feedback_bytes=0)
def mark_delivery(stage,sha256):
    file=pathof(stage,'receipt');require(digest(file)==sha256,'delivery_hash')
    require(not pathof(stage,'delivered').exists(),'already_sent')
    b=verify(json.loads(file.read_text()),pub(signer()))
    ref=log('DEV-delivered',stage=stage,packet=blobs(file),**b['exposure'])
    new(pathof(stage,'delivered'),ref.encode())
def submit_record(kind,path,stage=None,review=None):
    with exclusive():
        try:
            if kind=='D':return receive_direct(path)
            if kind=='E':return authorize_e(path,stage,review)
            if kind=='deliver':return mark_delivery(stage,review)
            raise ValueError('operation')
        except Exception as exc:
            # No user-controlled diagnostics or private item names in outward logs.
            err=type(exc).__name__
            ref=log('failed',role=kind,stage=stage,reason=err,packet=blobs(path) if path and path.is_file() else None)
            if kind=='E' and (stage or pathof(0,'accepted').exists()) and not (RUN/'stopped').exists():
                new(RUN/'stopped',ref.encode())
            raise RuntimeError('rejected '+err) from None
