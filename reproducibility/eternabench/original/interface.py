from pathlib import Path
import json, subprocess,sys,re,tempfile
from custody import P,O,h,dump,put
from metrics import require_numbers,observable_indices, panel
def evaluate(source,split,smoke=False):
    if split not in ('train','dev','test') or (smoke and split!='train'):raise ValueError('split')
    raw=(P/(split+'_inputs.json')).read_bytes()
    assert h(raw)==json.loads((O/'data_commitments.json').read_bytes())[split]['inputs']
    items=json.loads(raw)
    if smoke:items=items[:2]+items[:2]
    msg=dump(dict(source=source,items=items))
    with tempfile.TemporaryDirectory(dir=P) as tmp:
        cp=subprocess.run([sys.executable,'-I','-S','-B',str(Path('rule_runner.py').resolve())],cwd=tmp,env={'LC_ALL':'C.UTF-8'},
            input=msg,capture_output=True,text=True,timeout=330,close_fds=True)
    if cp.returncode or cp.stderr:raise ValueError('child failed')
    response=json.loads(cp.stdout)
    if 'error' in response:raise ValueError('child rejected '+response['error'])
    result=response['ok']
    if len(result)!=len(items):raise ValueError('item count')
    for x,y in zip(items,result):require_numbers(y,len(x))
    if smoke and result[:2]!=result[2:]:raise ValueError('determinism')
    return result
def project_vectors(rows,outputs):
    assert len(rows)==len(outputs)
    return {x['k']:[v[p] for p in x['pos']] for x,v in zip(rows,outputs)}
def parse_direct(data):
    """One TSV row per specified anonymous id. Strict order, no additions."""
    ids=[f'Q{i:02d}' for i in range(1,17)]
    out={}
    lines=data.strip('\r\n').splitlines()
    if len(lines)!=len(ids):raise ValueError('D row count')
    for i,line in zip(ids,lines):
        cols=line.split('\t')
        if cols[0]!=i or len(cols)!=7 or any(not re.fullmatch(r'-?(?:0|[1-9][0-9]?)(?:\.[0-9]{1,6})?',t) for t in cols[1:]):raise ValueError('D schema')
        vals=[float(t) for t in cols[1:]];require_numbers(vals,6);out[i]=vals
    return out
def direct_vectors(rows,parsed):
    ix=observable_indices(rows,True)
    mapping={k:i for v in panel() for k,i in zip(v['keys'],v['ids'])}
    out={}
    for x in rows:
        k=x['k']
        if k in ix:
            v=[None]*len(x['pos'])
            for j,n in zip(ix[k],parsed[mapping[k]]):v[j]=n
            out[k]=v
    return out
