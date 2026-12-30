"""Intake-only parser for the signed relay and the current author's literal response. Never executes a rule."""
import ast,difflib,html,re,os,subprocess
from journal import *
from rule_runner import valid
def frame(xml,n):
    raw=html.unescape(xml)
    if html.escape(raw,quote=False)!=xml:raise ValueError('XML transport')
    raw=raw.encode()
    msg=raw.replace(b'\r\n',b'\n')
    if msg.endswith(b'\n'):msg=msg[:-1]
    if len(msg)>18000 or b'\r' in msg or b'\x00' in msg or bytes([96,96,96]) in msg:raise ValueError('framing')
    lines=msg.split(b'\n')
    tags=[f'<<<C{n}.{kind}>>>'.encode() for kind in ('RECEIPT','PY','NOTE','END')]
    if any(lines.count(tag)!=1 for tag in tags) or lines[0]!=tags[0] or lines[2]!=tags[1] or lines[-1]!=tags[-1]:raise ValueError('boundaries')
    ix=lines.index(tags[2])
    source=b'\n'.join(lines[3:ix])+b'\n'
    note=b'\n'.join(lines[ix+1:-1])+b'\n'
    if not 1<=len(source)<=12288 or len(source.decode().splitlines())>240 or not 10<=len(note)<=2600:raise ValueError('limits')
    return raw,lines[1].decode(),source,note
def admit(xml,n,session,turn,manual):
    manifest()
    events,_=load()
    assert n in range(1,31) and re.fullmatch('[0-9a-f-]{36}',turn)
    assert any(e['kind']=='dispatch_attestation' and e.get('role')=='E' and e['session_sha256']==h(session) for e in events)
    assert not any(e['kind'] in ('terminal_begin','freeze_choice') or e.get('turn_sha256')==h(turn) for e in events)
    records=[e for e in events if e['kind']=='dev']
    assert len(records)==n and records[-1]['round']==n-1
    previous=records[-1]
    issued,=[e for e in events if e['kind']=='relay_prepared' and e['round']==n-1]
    assert not any(e['kind']=='ack' and e['round']==n-1 for e in events)
    packet=P/'events'/f'feedback_{n-1:02d}.json'
    full=P/'delivery'/f'Q17-C{n:02d}-private.txt'
    check(packet,previous['packet']);check(full,issued['identity'])
    verify(json.loads(packet.read_bytes()))
    assert full.read_bytes()[issued['header_bytes']:]==packet.read_bytes()
    raw,ack,code,note=frame(xml,n)
    expected='ACK '+previous['packet']['sha256']+' '+str(previous['packet']['bytes'])+' '+str(previous['eligible_rows'])
    assert ack==expected and h(ack)==issued['receipt_text_sha256'] and ack.encode() in full.read_bytes()[:issued['header_bytes']]
    folder=P/f'C{n:02d}_text'
    folder.mkdir(mode=0o700,exist_ok=False)
    files={'transport.txt':xml.encode(),'incoming.txt':raw,'source.py':code,'note.txt':note}
    for name,data in files.items():
        with (folder/name).open('xb') as f:f.write(data)
    add('C_ingress',round=n,session_sha256=h(session),turn_sha256=h(turn),relay=issued['identity'],receipt_sha256=h(ack),
        receipts={name:objref(folder/name) for name in files},executed=False)
    subprocess.run([sys.executable,'steward.py','ack','--receipt',previous['packet']['sha256'],'--reviewed'],check=True)
    prior=P/'events'/f'rule_{n-1:02d}.py'
    check(prior,previous['source'])
    valid(code.decode())
    assert h(code)!=h(prior.read_bytes()) and len(manual)>20
    diff=[(i1+1,i2,j1+1,j2) for op,i1,i2,j1,j2 in difflib.SequenceMatcher(None,prior.read_bytes().splitlines(),code.splitlines(),autojunk=False).get_opcodes() if op!='equal']
    calls=sorted(set(ast.unparse(x.func) for x in ast.walk(ast.parse(code)) if isinstance(x,ast.Call)))
    print('canonical source bytes',len(code),'lines',len(code.splitlines()),'sha256',h(code),'note bytes',len(note),'diff old to new ranges',diff,'calls',calls)
    print('admitted',add('C_admission',round=n,source=objref(folder/'source.py'),note=objref(folder/'note.txt'),prior=previous['source'],review=manual,
        delta_lines=diff,scope='one dev only, no test',confirmed_relay_bytes=issued['identity']['bytes']))
