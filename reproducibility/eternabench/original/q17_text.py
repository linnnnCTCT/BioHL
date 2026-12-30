"""Lossless E0 text ingress. This command never imports or executes the submission."""
from journal import *
def decode(raw):
    if len(raw)>17000:raise ValueError('size')
    normalized=raw.replace(b'\r\n',b'\n')
    if normalized.endswith(b'\n'):normalized=normalized[:-1]
    lines=normalized.split(b'\n')
    tags=[b'<<<E0.PY>>>',b'<<<E0.NOTE>>>',b'<<<E0.END>>>']
    if any(lines.count(t)!=1 for t in tags) or lines[0]!=tags[0] or lines[-1]!=tags[-1]:raise ValueError('frame')
    if b'\r' in normalized or b'\x00' in normalized or b'```' in normalized:raise ValueError('payload')
    split=lines.index(tags[1])
    code=b'\n'.join(lines[1:split])+b'\n'
    note=b'\n'.join(lines[split+1:-1])+b'\n'
    if not 1<=len(code)<=12288 or len(code.decode('utf-8').splitlines())>240 or not 10<=len(note)<=2600 or not note.decode('utf-8').strip():raise ValueError('limits')
    return code,note
def capture(raw,session,turn):
    manifest()
    prior=load()[0]
    if any(x['kind'] in ('E0_ingress','submission','dev','terminal_begin') for x in prior):raise ValueError('not the first message')
    if not any(x['kind']=='dispatch_attestation' and x.get('role')=='E' and x.get('session_sha256')==h(session) for x in prior):raise ValueError('unattested')
    if not turn:raise ValueError('missing provenance')
    code,note=decode(raw)
    folder=P/'E0_text'
    folder.mkdir(mode=0o700,exist_ok=False)
    files={'incoming.txt':raw,'source.py':code,'note.txt':note}
    for name,b in files.items():
        with (folder/name).open('xb') as f:f.write(b)
    return add('E0_ingress',session_sha256=h(session),turn_sha256=h(turn),entry=objref(O/'E-author.md'),receipts={n:objref(folder/n) for n in files},executed=False,labels=0)
if __name__=='__main__':
    os.umask(0o077)
    if len(sys.argv)!=4:raise SystemExit('expected raw-file session turn')
    print(capture(Path(sys.argv[1]).read_bytes(),sys.argv[2],sys.argv[3]))
