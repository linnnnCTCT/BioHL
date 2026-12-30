"""Calibration and locking. The only labels opened here are FIT."""
from pathlib import Path
import json,sys,hashlib,time
from states import *
from models import specs
from solve import build,predict
SOURCE=Path(__file__).resolve().parent
def verify_inputs(root,part):
    allow=['data/'+part+'_inputs.csv','cache/'+part+'.csv']
    if part=='fit':allow.append('data/fit.csv')
    manifest={k:v for v,k in (line.split('  ') for line in (SOURCE/'refs/source_manifest.txt').read_text().splitlines())}
    for k in allow:
        if sha(root/k)!=manifest[k]:raise ValueError(k)
def cohort(root,part):
    if part not in ('fit','dev'):raise ValueError(part)
    verify_inputs(root,part)
    return Cohort(load_inputs(root/'data'/f'{part}_inputs.csv'),root/'cache'/f'{part}.csv')
def fit_data(root):
    c=cohort(root,'fit')
    with open(root/'data/fit.csv') as f:
        target={r['id']:float(r['dg37']) for r in csv.DictReader(f)}
    return c,np.array([target[k] for k in c.obs])
def write(p,obj):
    with open(p,'x') as f:json.dump(obj,f,ensure_ascii=False,separators=(',',':'),sort_keys=True,allow_nan=False)
def run(root,out,names):
    for folder in ['parameters','dev','locks']: (out/folder).mkdir(parents=True,exist_ok=True)
    c,y=fit_data(root)
    files=[SOURCE/(n+'.py') for n in ['train','solve','states','models']]
    built={}
    for name in names:
        start=time.time()
        fit=build(c,name,y)
        p=out/'parameters'/f'{name}.json';write(p,fit)
        built[name]=sha(p)
        print('fit',name,len(fit['keys']),len(fit['history']),fit['gradient'],fit['response'],round(time.time()-start,3),flush=True)
    dev=cohort(root,'dev')
    for name,lock in built.items():
        p=out/'parameters'/f'{name}.json'
        if sha(p)!=lock:raise ValueError(name)
        g,unseen=predict(dev,json.loads(p.read_text()))
        q=out/'dev'/f'{name}.csv';save_predictions(q,dev.obs,g)
        write(out/'locks'/f'{name}.json',dict(parameters=lock,dev=sha(q),source={p.name:sha(p) for p in files},unseen=unseen,spec=specs[name]))
if __name__=='__main__':
    root,out=map(Path,sys.argv[1:3]);run(root,out,sys.argv[3:] or list(specs))
