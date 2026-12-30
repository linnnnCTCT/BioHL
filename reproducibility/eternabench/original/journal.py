"""Local append-only-by-convention audit chain, anchored externally by a signed manifest."""
import base64,json,datetime,os,sys
from pathlib import Path
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey,Ed25519PublicKey
from custody import P,O,h,dump,put
KEY=P/'signing.key'; FILE=P/'journal.jsonl'; PIN=O/'public_ed25519.hex'
def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def initialize():
    if KEY.exists() or PIN.exists() or FILE.exists():raise RuntimeError('already initialized')
    private=Ed25519PrivateKey.generate()
    with KEY.open('xb') as f:f.write(private.private_bytes_raw())
    KEY.chmod(0o600)
    PIN.write_text(private.public_key().public_bytes_raw().hex()+'\n')
def signed(payload):
    sig=Ed25519PrivateKey.from_private_bytes(KEY.read_bytes()).sign(dump(payload).encode())
    result=dict(payload=payload,signature=base64.b64encode(sig).decode())
    verify(result)
    return result
def verify(obj):
    pk=Ed25519PublicKey.from_public_bytes(bytes.fromhex(PIN.read_text().strip()))
    pk.verify(base64.b64decode(obj['signature'],validate=True),dump(obj['payload']).encode())
def load():
    out=[];last='0'*64
    for line in (FILE.read_bytes().splitlines() if FILE.exists() else []):
        obj=json.loads(line);verify(obj);d=obj['payload']
        assert d['index']==len(out) and d['previous']==last
        assert line==dump(obj).encode()
        out.append(d);last=h(line)
    return out,last
def add(kind,**meta):
    events,last=load()
    obj=signed(dict(kind=kind,index=len(events),previous=last,utc=now(),**meta))
    line=dump(obj).encode()
    with FILE.open('ab') as f:
        f.write(line+b'\n');f.flush();os.fsync(f.fileno())
    assert load()[1]==h(line)
    return h(line)
def objref(path):
    data=path.read_bytes()
    return dict(sha256=h(data),bytes=len(data))
def check(path,expected):
    if objref(path)!=expected:raise RuntimeError('checksum mismatch')
def manifest():
    x=json.loads((O/'freeze.json').read_bytes());verify(x)
    for path,identity in x['payload']['files'].items():check(Path(path),identity)
    events,_=load()
    if not events or events[0]['manifest']!=objref(O/'freeze.json'):raise RuntimeError('genesis mismatch')
    return x['payload']
