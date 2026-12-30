"""A single, registered, full development evaluation. No partial development scoring."""
import csv, hashlib, importlib.util, json, math, sys
from collections import defaultdict
from pathlib import Path
from statistics import mean
from datetime import datetime, timezone


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat(timespec='microseconds')


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def save(path, obj):
    with path.open('x', encoding='utf-8') as f:
        print(json.dumps(obj, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False), file=f)


def official(path):
    check(digest(path)=='63da24653fe2446a4ceb88a7d1dcb5b28c6beb537a7c91544dec7000df34407e','Scorer changed')
    spec=importlib.util.spec_from_file_location('s1_official',path)
    evaluator=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(evaluator)
    return evaluator


def sgn(x):
    return int(x>1e-12)-int(x< -1e-12)


def summarize(blocks, fn):
    bg=defaultdict(list)
    for (b,i,j), vals in blocks.items():
        z=[x for v in vals if (x:=fn(*v)) is not None]
        if z:
            bg[b].append(mean(z))
    return mean(mean(v) for v in bg.values()) if bg else None


def differences(inputs,values,field):
    q={k:float(v[field]) for k,v in values.items()}
    return {k:q[k]-q[r['single1']]-q[r['single2']] for k,r in inputs.items() if r['single2']}


def direction(blocks):
    # Reference direction on nonzero true interactions. Numerical ties earn no hits.
    pos=summarize(blocks,lambda y,p,l,h: int(sgn(p)==1) if sgn(y)==1 else None)
    neg=summarize(blocks,lambda y,p,l,h: int(sgn(p)==-1) if sgn(y)==-1 else None)
    return dict(accuracy=summarize(blocks,lambda y,p,l,h: int(sgn(y)==sgn(p)) if sgn(y) else None),
                balanced_accuracy=(pos+neg)/2 if pos is not None and neg is not None else None,
                positive_recall=pos,negative_recall=neg,
                numeric_ties=sum(not sgn(p) for rows in blocks.values() for _,p,_,_ in rows),
                nonzero_targets=sum(bool(sgn(y)) for rows in blocks.values() for y,_,_,_ in rows),
                envelope_hits=summarize(blocks,lambda y,p,l,h: int(l<=p<=h)),
                signed_residual_model_minus_observation=summarize(blocks,lambda y,p,l,h: p-y))


def compare(x, truth, cur, prev, labels):
    blocks=defaultdict(list)
    result=defaultdict(int)
    for k,new in cur.items():
        b=x[k]
        old=prev[k]
        y=truth[k]
        e0,e1=abs(old-y),abs(new-y)
        l,h=map(float,(labels[k]['interaction_low'],labels[k]['interaction_high']))
        blocks[b['background'],b['pos1'],b['pos2']].append((e1-e0,))
        result[['improved','unchanged','worsened'][sgn(e1-e0)+1]]+=1
        result['predicted_sign_reversals']+=int(sgn(old)*sgn(new)<0)
        result['corrected_direction']+=int(sgn(old)!=sgn(y) and sgn(new)==sgn(y) and sgn(y)!=0)
        result['lost_direction']+=int(sgn(old)==sgn(y) and sgn(new)!=sgn(y) and sgn(y)!=0)
        result['entered_envelope']+=int(not l<=old<=h and l<=new<=h)
        result['left_envelope']+=int(l<=old<=h and not l<=new<=h)
        result['both_outside_envelope']+=int(not l<=old<=h and not l<=new<=h)
        result['both_inside_envelope']+=int(l<=old<=h and l<=new<=h)
    result['weighted_delta_MAE']=summarize(blocks,lambda v:v)
    for z in blocks.values():
        result['blocks_'+['improved','unchanged','worsened'][sgn(mean(v[0] for v in z))+1]]+=1
    return dict(result)


def main():
    rd,root,source=map(Path,sys.argv[1:4])
    prereg=json.loads((rd/'registration.json').read_text())
    num=prereg['n']
    token=f'{num:02d}'
    out=root/token
    check(not (rd/'result.json').exists() and not (out/'started.json').exists(),'Already evaluated')
    check(digest(rd/'predict.py')==prereg['code_sha256'],'Version mismatch')
    check(digest(rd/'plan.md')==prereg['plan_sha256'],'Plan mismatch')
    check(digest(Path(__file__))==prereg['evaluator_sha256'],'Scoring wrapper mismatch')
    check(not any((rd/'frozen').iterdir()),'Unexpected artifacts')
    inp=source/'data/dev.csv'
    check(digest(inp)=='58e45c07617feb7d01fd32e0a906f26fa5f0dfe91bd4c6f4514920008905a517','Not the full registered dev batch')
    ev=official(source/'evaluate.py')
    path=out/'dev.csv'
    sha=digest(path)
    if num==0:
        check(sha=='4a59c2dcd727160c4835962780359baae1399d495298ad46e530faa8c0102e8b','Prior changed')
    for i in range(num):
        prior=json.loads((rd.parent/f'{i:02d}'/'result.json').read_text())
        check(sha!=prior['pred_sha256'],'Identical predictions, not a new candidate')
    x=ev.table(inp)
    lab=ev.table(root/'feedback/dev.csv')
    pred=ev.table(path)
    check(len(x)==12299 and x.keys()==lab.keys()==pred.keys(),'Incomplete batch')
    estimate=differences(x,pred,'ddg_pred')
    with (out/'I.csv').open('x',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('uid','single1','single2','interaction_pred'))
        for k,val in estimate.items():
            w.writerow((k,x[k]['single1'],x[k]['single2'],repr(val)))
    started=dict(start_utc=now(),n=num,pred_sha256=sha,
                 registration_sha256=digest(rd/'registration.json'),I_sha256=digest(out/'I.csv'))
    save(out/'started.json',started)
    metrics=ev.calculate(x,lab,pred)
    save(out/'official.json',metrics)
    truth=differences(x,lab,'ddg')
    blocks=defaultdict(list)
    for k,v in estimate.items():
        r=x[k]
        blocks[r['background'],r['pos1'],r['pos2']].append((truth[k],v,float(lab[k]['interaction_low']),float(lab[k]['interaction_high'])))
    supplementary=direction(blocks)
    paired={}
    for index in prereg['compare']:
        base=ev.table(root/f'{index:02d}'/'dev.csv')
        paired[str(index)]=compare(x,truth,estimate,differences(x,base,'ddg_pred'),lab)
    result=dict(**started,official=metrics,interaction_extra=supplementary,paired=paired,end_utc=now())
    save(rd/'result.json',result)
    print(num, 'I MAE', metrics['interaction']['mae'],'Spearman',metrics['interaction']['spearman'],
          'D2 MAE',metrics['double']['mae'],'direction',supplementary['accuracy'])
    if paired:
        print('vs parent',paired[str(prereg['parent'])])


if __name__=='__main__':
    main()
