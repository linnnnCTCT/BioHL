"""Retrieve existing, individually approved botanical X-ray records from wwPDB, at most two requests per second."""
from metadata import *
import os, httpx, time, threading
from concurrent.futures import ThreadPoolExecutor
# Assessed by accession order in the exact snapshot hashed below. Only named housekeeping,
# metabolic, light response and growth functions pass. No uncharacterized or defence targets.
ara=[0,2,3,6,7,8,10,11,12,13,14,15,16,17,19,21,24,25,26,27,28,29,30,31,32,33,35,36,37,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,57,58,59,60,61,62,63,64,65,66,67,68,69,70,72,74,75,76,77,78,79,80,81,82,83,84,85,86,88,89,90,91,92,93,94,95,96,97,98,99,100,101,102,103,104,105,106,107,108,109,110,111,112,113,115,116,117,118,119,120,121,123,124,125,126,127,128,129,130,131,132,133,135,136,137,138,139,141,142,144,146,147,148,149,150,151,152,153,154,155,158,159,160,162,164,166,167,168,169,171,172,173,174,176,177,178,179,180,181,183,185,186,188,189,190,191,192,194,195,196,197,198,199,200,201,202,205,206,207,208,209,211,212,213,215,216,217,218,219,221,222,225,226,227,228,230,231,232,233,235,237]
from plants import SPEC, reference
other=[0,1,2,3,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,21,22,23,24,26,27,29,31,32,33,35,38,39,42,43,44,45,47,49,50,51,53,54,55,56,57,58,59,61,64,65,68,69,71,72,74]
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def choose():
    assert digest(meta/'ara.fa.gz')=='006afb0d729e1fb207824bd48e6100d05fd6d36292120c0a4c6bce343f6259a4'
    candidates=json.loads((root/'filtered.json').read_text())
    sel={x['acc'] for x in candidates}
    active={}
    for s in gzip.open(meta/'ara.fa.gz','rt'):
        if s[0]=='>' and s.split('|')[1] in sel:
            assert ' OX=3702 ' in s
            active[s.split('|')[1]]=s.strip().split(" ",1)[1].split(' OS=')[0]
    assert len(active)==238
    names=dict(sorted(active.items()))
    assert hashlib.sha256(json.dumps(names).encode()).hexdigest()=='341cadec5309fbf4e2832e4a05adf505953bb1521f80d58eab6d3b49d727dece'
    allow=set(list(names)[i] for i in ara)
    out=[i for i in candidates if i['tax']=='3702' and i['acc'] in allow]
    extra={}
    for t in SPEC:
        if t=='3702':continue
        selected={x['acc'] for x in candidates if x['tax']==t}
        for line in gzip.open(reference(t),'rt'):
            if line.startswith('>sp|') and line.split('|')[1] in selected and ' OX='+t+' ' in line:
                extra[line.split('|')[1]]=t+' '+line.strip().split(' ',1)[1].split(' OS=')[0]
    assert hashlib.sha256(json.dumps(dict(sorted(extra.items()))).encode()).hexdigest()=='3e62a1ac6a5a90e0cd17287ba15b2331caa4ad58c8f57b2da59b4f563b31ee12'
    extras={sorted(extra)[i] for i in other}
    return out+[i for i in candidates if i['tax']!='3702' and i['acc'] in extras and extra[i['acc']].startswith(i['tax']+' ')]
def archive(p):
    return 'https://files.wwpdb.org/pub/pdb/data/structures/divided/mmCIF/'+p[1:3]+'/'+p+'.cif.gz'
def fetch(records):
    os.umask(0o077)
    target=root/'cif';target.mkdir(exist_ok=True)
    stop=threading.Event();lock=threading.Lock();last=[0.]
    def get(x):
        if stop.is_set():return 'stopped'
        p=x['p'];f=target/(p+'.cif.gz')
        if f.exists():return 'cached'
        with lock:
            time.sleep(max(0,.55-time.monotonic()+last[0]));last[0]=time.monotonic()
            if stop.is_set():return 'stopped'
        try:
            r=client.get(archive(p))
            code=r.status_code
            if code in [401,403,407,429,451] or 'x-proxy-error' in r.headers or 'blocked' in str(r.headers.get('x-error','')).lower():stop.set()
            if code==200:
                if not gzip.decompress(r.content).startswith(b'data_'+p.upper().encode()):return 'mismatch'
                f.write_bytes(r.content)
            code=str(code)
        except Exception as e:
            code=type(e).__name__
        with lock:
            with open(root/'access.jsonl','a') as a:a.write(json.dumps([p,code,time.time()])+'\n')
        return code
    with httpx.Client(timeout=50) as client, ThreadPoolExecutor(3) as pool:
        n=co.Counter()
        for r in pool.map(get,records):
            n[r]+=1
            if sum(n.values())%50==0:print(dict(n),flush=True)
        print('final',dict(n),flush=True)
    if stop.is_set():raise SystemExit('Access restriction. Stop.')
if __name__=='__main__':
    rows=choose();print('eligible',len(rows),len(ara)+len(other),flush=True)
    fetch(rows)
