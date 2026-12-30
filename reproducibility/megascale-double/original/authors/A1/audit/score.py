"""唯一开发评分点。先验证两批预测，拒绝重复启动。"""
from common import *
import importlib.util,sys
from collections import defaultdict,Counter
from statistics import fmean
from itertools import chain

def evaluator():
    p=SRC/'evaluate.py'
    assert sha(p)=='63da24653fe2446a4ceb88a7d1dcb5b28c6beb537a7c91544dec7000df34407e'
    spec=importlib.util.spec_from_file_location('contract',p)
    ev=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ev)
    return ev

def checksums(path,sink):
    raw=path.read_bytes()
    assert raw.startswith(b'uid,ddg_pred\n') and raw.endswith(b'\n') and b'\r' not in raw
    prefix=hashlib.sha256(raw).digest()
    with sink.open('xb') as fp:
        for k,row in enumerate(csv.DictReader(raw.decode().splitlines()),1):
            fp.write(hashlib.sha256(prefix+k.to_bytes(8,'big')+row['ddg_pred'].encode('ascii')).digest())

def diagnostics(x,l,p,prior,private):
    p={k:float(v['ddg_pred']) for k,v in p.items()}
    q={k:float(v['ddg_pred']) for k,v in prior.items()} if prior else {}
    y={k:float(v['ddg']) for k,v in l.items()}
    groups=defaultdict(lambda:defaultdict(list))
    counts=Counter()
    cmp=defaultdict(list)
    def sign(t):return (t>0)-(t<0)
    with private.open('x',newline='') as f:
        csvout=csv.writer(f,lineterminator='\n')
        csvout.writerow(('uid','D_error','I_pred','I_error'))
        for k,r in x.items():
            a,b=r['single1'],r['single2']
            if not b:
                csvout.writerow([k,p[k]-y[k],'',''])
                continue
            g=(r['background'],r['pos1'],r['pos2'])
            t=y[k]-y[a]-y[b]
            v=p[k]-p[a]-p[b]
            csvout.writerow([k,p[k]-y[k],v,v-t])
            lo,hi=float(l[k]['interaction_low']),float(l[k]['interaction_high'])
            ok=sign(v)==sign(t)
            m=groups['direction']
            m[g].append(ok)
            if t:groups['positive_recall' if t>0 else 'negative_recall'][g].append(ok)
            if lo>0 or hi<0:groups['envelope_excludes_zero'][g].append(ok)
            groups['residual_mean'][g].append(v-t)
            groups['outside_envelope'][g].append(v<lo or v>hi)
            counts['I_rows']+=1
            counts['zero_true']+=int(t==0)
            counts['zero_estimate']+=int(v==0)
            counts['envelope_excludes_zero']+=int(lo>0 or hi<0)
            if q:
                u=q[k]-q[a]-q[b]
                err0,err1=abs(u-t),abs(v-t)
                delta=err1-err0
                cmp[g].append(delta)
                counts['better' if delta<0 else 'worse' if delta>0 else 'unchanged']+=1
                counts['sign_repaired']+=int(sign(u)!=sign(t) and ok)
                counts['sign_lost']+=int(sign(u)==sign(t) and not ok)
                counts['large_fixed']+=int(err0>=0.5 and err1<=0.2)
                counts['large_new']+=int(err0<=0.2 and err1>=0.5)
                counts['large_remaining']+=int(err0>=0.5 and err1>=0.5)
                groups['gain_part'][g].append(max(0.0,-delta))
                groups['loss_part'][g].append(max(0.0,delta))
    ans={k:bygroup(v) for k,v in groups.items()}
    ans['balanced_accuracy']=(ans['negative_recall']+ans['positive_recall'])/2
    if cmp:
        diff=defaultdict(list)
        for g,z in cmp.items():
            diff[g[0]].append(fmean(z))
        d=[fmean(z) for z in diff.values()]
        ans.update(weighted_delta=fmean(d),backgrounds_better=sum(t<0 for t in d),
                   backgrounds_worse=sum(t>0 for t in d),
                   pairs_better=sum(fmean(z)<0 for z in cmp.values()),
                   pairs_worse=sum(fmean(z)>0 for z in cmp.values()),
                   leave_one_background_delta_range=[(sum(d)-max(d))/(len(d)-1),(sum(d)-min(d))/(len(d)-1)])
    ans['row_counts']=dict(counts)
    return ans

def main(n):
    z=number(n)
    d=TRIALS/z
    w=WORK/z
    meta=load(d/'pre.json')
    prev=meta.get('leader')
    pred=load(d/'predicted.json')
    assert n==meta['trial'] and meta['utc']<=pred['utc'] and (not n or best(n)==prev)
    ev=evaluator()
    data={}
    for tag in ('fit','dev'):
        path=w/(tag+'.csv')
        assert sha(path)==pred[tag]
        assert all(load(TRIALS/number(i)/'predicted.json')['dev']!=pred['dev'] for i in range(n))
        x=ev.table(SRC/'data'/(tag+'.csv'))
        p=ev.table(path)
        assert set(x)==set(p) and all(set(r)=={'uid','ddg_pred'} and math.isfinite(float(r['ddg_pred'])) for r in p.values())
        checksums(path,d/(tag+'.rowsha'))
        data[tag]=(x,p)
    result={'trial':n,'compare_to':prev}
    for tag in ('fit','dev'):
        x,p=data[tag]
        lfile=FEED/(tag+'.csv')
        assert sha(lfile)==load(ROOT/'audit/unpack.json')['check'][tag+'.csv']['label_file_sha256']
        labels=ev.table(lfile)
        assert set(x)==set(labels)
        q=ev.table(WORK/number(prev)/(tag+'.csv')) if prev is not None else None
        dump(d/(tag+'_start.json'),dict(start=now(),prediction_sha256=pred[tag],pre_sha256=sha(d/'pre.json')))
        result[tag]=ev.calculate(x,labels,p)
        dump(d/(tag+'_official.json'),result[tag])
        result[tag+'_diagnostics']=diagnostics(x,labels,p,q,w/(tag+'.residual.csv'))
    result['utc']=now()
    dump(d/'result.json',result)
    for tag in ('fit','dev'):
        r=result[tag]
        v=result[tag+'_diagnostics']
        print(z,tag,*(round(a,6) if a!=None else 'NA' for a in [r['interaction']['mae'],r['interaction']['spearman'],r['double']['mae'],r['single']['mae'],v['residual_mean'],v['direction'],v.get('weighted_delta')]), v.get('backgrounds_better'),v.get('pairs_better'))
if __name__=='__main__':main(int(sys.argv[1]))
