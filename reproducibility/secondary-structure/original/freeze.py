"""Lock the family-disjoint split and panel before any DSSP assignment or author action."""
from collect import root,meta,digest,os,hashlib,json,co
import itertools,sys
from pathlib import Path
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey,Ed25519PublicKey
from cryptography.hazmat.primitives.serialization import Encoding,PrivateFormat,PublicFormat,NoEncryption
from datetime import datetime,timezone
from base64 import b64encode,b64decode
PANEL=['AS','AM','BM','BL','MS','MM','ML','MM','ML']
def canon(x):return (json.dumps(x,sort_keys=True,ensure_ascii=True,separators=(',',':'))+'\n').encode()
def sha(b):return hashlib.sha256(b).hexdigest()
def stamp():return datetime.now(timezone.utc).isoformat(timespec='seconds')
def tag(s):return sha(('plant-ss3/v1/20261230/'+s).encode())
def new(path,data,priv=True):
    if not path.parent.exists():path.parent.mkdir(parents=True)
    with open(path,'xb') as f:f.write(data)
    if priv:os.chmod(path,0o600)
def signer():
    file=root/'custodian.seed'
    if not file.exists():
        k=Ed25519PrivateKey.generate()
        new(file,k.private_bytes(Encoding.Raw,PrivateFormat.Raw,NoEncryption()))
    return Ed25519PrivateKey.from_private_bytes(file.read_bytes())
def pub(k):return k.public_key().public_bytes(Encoding.Raw,PublicFormat.Raw).hex()
def sign(obj):
    k=signer();b=canon(obj)
    out=dict(body=obj,public=pub(k),sig=b64encode(k.sign(b)).decode())
    verify(out,pub(k));return out
def verify(env,public):
    assert set(env)=={'body','public','sig'} and public==env['public']
    Ed25519PublicKey.from_public_bytes(bytes.fromhex(public)).verify(b64decode(env['sig'],validate=True),canon(env['body']))
    return env['body']
def counts(rows):
    return dict(chains=len(rows),groups=len({x['group'] for x in rows}),residues=sum(x['L'] for x in rows),
                scorable=sum(x['count'] for x in rows),length=co.Counter(x['length_bin'] for x in rows),
                structure=co.Counter(x['class'] for x in rows),taxa=len({x['tax'] for x in rows}))
def partition():
    groups=json.loads((root/'groups.json').read_text())
    bygrp={}
    for g in groups:
        group=tag('component/'+','.join(sorted(i['acc'] for i in g)))[:16]
        bygrp[group]=[dict(x,group=group,id=tag('id/'+x['p']+'/'+x['chain'])[:12]) for x in g]
    assert len(bygrp)==54
    pool={k for k,g in bygrp.items() if len(g)<=4}
    dev=set();test=set();panel=[]
    def assign(cells,name,dest):
        for j,cell in enumerate(cells):
            fits=[x for k in pool for x in bygrp[k] if x['class']+x['length_bin']==cell]
            r=min(fits,key=lambda x:tag(f'{name}/{j}/'+x['id']))
            k=r['group'];dest.add(k);pool.remove(k)
            if name=='panel':panel.append(r['id'])
    assign(PANEL,'panel',test)
    assign(['AS','AM','BL','BM','MS','MM','ML'],'dev',dev)
    # Remaining slots depend only on class/length and a fixed hash. Whole families only.
    def rest(dest,n,name):
        keys=sorted(pool,key=lambda k:(-len(bygrp[k]) if name=='dev2' else 0,tag(name+'/'+k)))
        for k in keys[:n-len(dest)]:pool.remove(k);dest.add(k)
    rest(dev,12,'dev2');rest(test,18,'test2')
    panel.sort(key=lambda k:tag('shuffle/'+k))
    data={s:[] for s in ['train','dev','test']}
    for k,g in bygrp.items():
        data['test' if k in test else 'dev' if k in dev else 'train']+=g
    for g in data.values():g.sort(key=lambda i:i['id'])
    data['panel']=panel
    return data
def describe(data):
    p={x['id']:x for x in data['test']}
    info={n:counts(rows) for n,rows in data.items() if n!='panel'}
    info['panel']=counts([p[i] for i in data['panel']])
    return info
def validate(data):
    info=describe(data)
    for key,n,g,c in [('train',70,20,2),('dev',15,10,2),('test',20,15,3),('panel',9,9,2)]:
        h=info[key]
        assert h['chains']>=n and h['groups']>=g
        assert all(h['structure'][k]>=c for k in 'ABM') and all(h['length'][k]>=c for k in 'SML')
    allrows=sum([data[k] for k in ('train','dev','test')],[])
    assert len(allrows)==len({x['seq'] for x in allrows})==len({x['acc'] for x in allrows})==len({x['id'] for x in allrows})==130
    assert sum(info[k]['groups'] for k in ('train','dev','test'))==len({x['group'] for x in allrows})==54
    assert len(data['panel'])==9 and info['panel']['residues']<=3000
    return info
def freeze():
    os.umask(0o077)
    data=partition();info=validate(data)
    new(root/'lock.json',canon(data))
    panel=[(i,next(x['seq'] for x in data['test'] if x['id']==i)) for i in data['panel']]
    pack=''.join(i+'\t'+s+'\n' for i,s in panel).encode()
    new(root/'D-input.tsv',pack)
    src={p.name:digest(p) for p in sorted(meta.iterdir()) if p.is_file()}
    m=dict(version='plant-ss3/1',at=stamp(),counts=info,manifest_sha256=digest(root/'lock.json'),
            archive_index=sha(canon(sorted([digest(p) for p in (root/'cif').glob('*.gz')]))),
            inputs_sha256=sha(pack),inputs_bytes=len(pack),files=src,
            code={s:digest(Path(s)) for s in ['metadata.py','collect.py','inspect_native.py','plants.py','groups.py','freeze.py','PREREG.md']})
    sealed=sign(m);new(root/'freeze.json',canon(sealed))
    print('freeze',digest(root/'freeze.json'),'pubkey',sealed['public'])
    print('panel',sha(pack),len(pack));print(json.dumps(info))
def checked():
    e=json.loads((root/'freeze.json').read_text());m=verify(e,pub(signer()))
    assert m['manifest_sha256']==digest(root/'lock.json') and m['inputs_sha256']==digest(root/'D-input.tsv')
    data=json.loads((root/'lock.json').read_text());assert describe(data)==m['counts']
    for s,h in m['code'].items():assert digest(Path(s))==h
    return data
if __name__=='__main__':
    if sys.argv[1:] == ['seal']:freeze()
    else:print(json.dumps(describe(partition())))
