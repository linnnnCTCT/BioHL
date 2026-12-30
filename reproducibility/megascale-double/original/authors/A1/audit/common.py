from pathlib import Path
import hashlib,json,datetime,csv,math,os

ROOT=Path(__file__).resolve().parents[1]
SRC=Path(os.getenv("S1_SOURCE",ROOT.parent/'materials/input')).resolve()
FEED=Path(os.getenv("S1_FEEDBACK",ROOT.parent/'private/feedback')).resolve()
WORK=Path(os.getenv("S1_WORK",ROOT.parent/'private/study')).resolve()
TRIALS=ROOT/'rounds'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_text())
def dump(p,obj):
    with Path(p).open('x',encoding='utf-8') as f:
        json.dump(obj,f,sort_keys=True,ensure_ascii=False,allow_nan=False,indent=2)
        f.write('\n')
def finger(p):
    files=sorted(q for q in Path(p).rglob('*') if q.is_file())
    tree=''.join(sha(q)+'  '+q.relative_to(p).as_posix()+'\n' for q in files)
    return hashlib.sha256(tree.encode()).hexdigest()
def number(i):return f'{int(i):02d}'
def key(d,n):
    y=d['dev']
    s=y['interaction']['spearman']
    return (y['interaction']['mae'],-s if s is not None else math.inf,y['double']['mae'],int(n))
def best(before):
    return min(range(before),key=lambda n:key(load(TRIALS/number(n)/'result.json'),n))
def bygroup(v):
    from collections import defaultdict
    from statistics import fmean
    b=defaultdict(list)
    for k,a in v.items():
        if a: b[k[0]].append(fmean(a))
    return fmean(fmean(z) for z in b.values()) if b else None
