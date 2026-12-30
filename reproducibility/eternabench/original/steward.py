"""Custodian operations only. One operator, one incoming artifact at a time."""
import os
for setting in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[setting]='1'
import argparse,sys,json,datetime,subprocess,re,time,io
from pathlib import Path
from journal import *
from interface import evaluate,project_vectors,parse_direct,direct_vectors
from metrics import load_rows,feedback,aggregate,compare
STEPS=(1,3,5,10,15,20,25,30)
CUT='2026-12-29T23:25:00+00:00'
END='2026-12-29T23:58:00+00:00'
A=P/'events'
def stamp(data,path):
    if path.exists():raise ValueError('artifact exists')
    with path.open('xb') as f:f.write(data)
    return objref(path)
def latest(events,kind):
    return next((t for t in reversed(events) if t['kind']==kind),None)
def guard(ok):
    if not ok:raise ValueError('precondition')
def packetnum(r):return A/f'feedback_{r:02d}.json'
def rulenum(r):return A/f'rule_{r:02d}.py'
def dispatch_d():
    events,_=load()
    guard(not latest(events,'D_issued') and not latest(events,'terminal_begin'))
    # User-authorized direct channel may access this packet only. No ticket, code or outside sources.
    item=P/'direct_only.txt'
    return add('D_issued',packet=objref(item),constructs=16,queries=96,labels=0)
def accept_d(data,receipt):
    events,_=load();issue=latest(events,'D_issued')
    guard(issue and not latest(events,'D_response') and not latest(events,'terminal_begin'))
    guard(issue['packet']['sha256']==receipt)
    path=A/'D.tsv'
    ref=stamp(data,path)
    try:parse_direct(data.decode())
    except Exception:
        add('D_response',valid=False,artifact=ref,delivered_input=issue['packet'],received_labels=0)
        raise
    return add('D_response',valid=True,artifact=ref,delivered_input=issue['packet'],received_labels=0)
def step(source,note,response_id):
    guard(now()<CUT)
    events,tip=load()
    guard(not latest(events,'freeze_choice') and not latest(events,'terminal_begin'))
    history=[x for x in events if x['kind']=='dev']
    r=len(history);guard(r<=30)
    prior=history[-1] if r else None
    if r:
        ack=latest(events,'ack')
        guard(ack and ack['round']==r-1 and ack['sha256']==response_id)
        guard(response_id==prior['packet']['sha256'])
    else:guard(response_id==objref(O/'E-author.md')['sha256'])
    guard(10<=len(note)<=2600 and len(source)<=12288)
    guard(not any(e['source']['sha256']==h(source) for e in history))
    start=time.monotonic()
    # The human/custodian checks provenance, permitted mechanisms, source diff and disclosure before --reviewed.
    entry=add('submission',round=r,source_sha256=h(source),source_bytes=len(source),note_sha256=h(note),
        note_bytes=len(note),responds_to=response_id,manual_review=True)
    evaluate(source.decode(),'train',smoke=True)
    dest=rulenum(r)
    if dest.exists():raise ValueError('round already used')
    sf=stamp(source,dest)
    nf=stamp(note,A/f'note_{r:02d}.txt')
    out=evaluate(source.decode(),'dev')
    rows=load_rows('dev')
    prediction=project_vectors(rows,out)
    seen=set()
    for t in history:
        old=A/f'used_{t["round"]:02d}.json'
        check(old,t['row_commitment'])
        seen.update(json.loads(old.read_bytes()))
    metrics,_=aggregate(rows,prediction)
    ag=stamp(dump(metrics).encode()+b'\n',A/f'dev_{r:02d}.json')
    if r<30:
        report,used=feedback(rows,prediction,seen,r,metrics)
        payload=signed(dict(parent_event=entry,source_sha256=sf['sha256'],**report))
        part=stamp(dump(payload).encode()+b'\n',packetnum(r))
        exposure_bytes=len(dump(report['matched_counterexamples']).encode()) if used else 0
    else:
        used=[];part=None;exposure_bytes=0
    age=round(time.monotonic()-start,3)
    commitment=stamp(dump(used).encode()+b'\n',A/f'used_{r:02d}.json')
    return add('dev',round=r,source=sf,note=nf,dev_metrics=ag,packet=part,eligible_rows=len(used),counterexample_bytes=exposure_bytes,
               row_commitment=commitment,previous_exposed_rows=len(seen),candidate=r in STEPS,run_seconds=age,
               full_dev_calls=1,test_calls=0)
def ack(receipt):
    events,_=load();v=latest(events,'dev'); prev=latest(events,'ack')
    guard(v and v['packet'] and not latest(events,'freeze_choice') and (not prev or prev['round']<v['round']))
    guard(v['packet']['sha256']==receipt)
    check(packetnum(v['round']),v['packet'])
    return add('ack',round=v['round'],sha256=receipt,observed_rows=v['eligible_rows'],packet_bytes=v['packet']['bytes'],
        counterexample_bytes=v['counterexample_bytes'])
def freeze(reason):
    guard(reason in ('budget','scheduled_cutoff','deadline','complete30','platform_stop','author_stopped'))
    events,_=load()
    guard(not latest(events,'freeze_choice') and not latest(events,'terminal_begin'))
    rounds=[x['round'] for x in events if x['kind']=='dev']
    guard(rounds and rounds==list(range(len(rounds))) and (reason!='complete30' or rounds[-1]==30))
    picked=max([i for i in rounds if i in STEPS],default=None)
    return add('freeze_choice',reason=reason,last_round=rounds[-1],selected=picked,include_E0=True)
def final():
    events,_=load();frozen=latest(events,'freeze_choice');direct=latest(events,'D_response')
    guard(frozen and not latest(events,'terminal_begin') and not (A/'terminal.lock').exists())
    if not direct:guard(frozen['reason'] in ('deadline','budget','platform_stop','author_stopped'))
    stamp(now().encode(),A/'terminal.lock')
    add('terminal_begin',selected=frozen['selected'])
    import baseline
    history=[t for t in events if t['kind']=='dev']
    first=history[0]
    last=frozen['selected']
    methods={}
    for label,index in [('E0',0),('E1',last)]:
        if index is None:continue
        check(rulenum(index),history[index]['source'])
        methods[label]=evaluate(rulenum(index).read_text(),'test')
    model=baseline.train()
    rows=load_rows('test')
    pred={l:project_vectors(rows,est) for l,est in methods.items()}
    pred.update(baseline.predict(rows,model))
    if direct and direct['valid']:
        check(A/'D.tsv',direct['artifact'])
        pred['D']=direct_vectors(rows,parse_direct((A/'D.tsv').read_text()))
    dev_result={}
    for label,index in [('E0',0),('E1',last)]:
        if index is None:continue
        path=A/f'dev_{index:02d}.json'
        check(path,history[index]['dev_metrics']);dev_result[label]=json.loads(path.read_bytes())
    dev_rows=load_rows('dev')
    for name,dev_p in baseline.predict(dev_rows,model).items():
        dev_result[name]=aggregate(dev_rows,dev_p)[0]
    reports={'dev':{'metrics':dev_result},'accounting':dict(author_received_rows=sum(x.get('observed_rows',0) for x in events),
        author_received_bytes=sum(x.get('packet_bytes',0) for x in events),rounds=len(history)-1,selection=frozen,
        D_valid=bool(direct and direct['valid']),failures=sum(x['kind']=='failure' for x in events))}
    for tag,small in [('test',False),('panel',True)]:
        results={k:aggregate(rows,v,small) for k,v in pred.items() if small or k!='D'}
        tests=[('E1','E0'),('D','E0'),('E1','D'),('E0','HGB'),('E1','HGB'),('E0','eternafold_B_trainiso'),
            ('E1','eternafold_B_trainiso'),('E0','vienna_2_trainiso'),('E1','vienna_2_trainiso')]
        reports[tag]=dict(metrics={k:v[0] for k,v in results.items()},
             paired_advantages={a+'_vs_'+b:compare(results[a][1],results[b][1]) for a,b in tests if a in results and b in results})
    rec=stamp(dump(signed(reports)).encode()+b'\n',O/'terminal_result.json')
    return add('terminal_complete',aggregate=rec,test_passes=1)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['issueD','acceptD','dev','ack','freeze','terminal','status'])
    parser.add_argument('--artifact',type=Path);parser.add_argument('--note',type=Path)
    parser.add_argument('--receipt');parser.add_argument('--reason');parser.add_argument('--reviewed',action='store_true')
    a=parser.parse_args()
    manifest()
    if a.action=='status':
        e,z=load()
        print(dump(dict(events=len(e),tip=z,dev_passes=sum(x['kind']=='dev' for x in e),
          received_rows=sum(x.get('observed_rows',0) for x in e),received_packet_bytes=sum(x.get('packet_bytes',0) for x in e),
          test_started=bool(latest(e,'terminal_begin')),test_done=bool(latest(e,'terminal_complete')))))
        return
    guard(a.reviewed and now()<END)
    A.mkdir(exist_ok=True,mode=0o700)
    try:
        if a.action=='issueD':tip=dispatch_d()
        elif a.action=='acceptD':tip=accept_d(a.artifact.read_bytes(),a.receipt)
        elif a.action=='dev':tip=step(a.artifact.read_bytes(),a.note.read_bytes(),a.receipt)
        elif a.action=='ack':tip=ack(a.receipt)
        elif a.action=='freeze':tip=freeze(a.reason)
        elif a.action=='terminal':tip=final()
        print('signed',a.action,tip)
    except Exception as exc:
        tip=add('failure',action=a.action,error_class=type(exc).__name__)
        print('stopped',a.action,type(exc).__name__,tip,file=sys.stderr)
        sys.exit(1)
if __name__=='__main__':main()
