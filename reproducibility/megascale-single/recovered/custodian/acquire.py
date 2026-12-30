"""Verify local sources. Only --fetch requests missing, public, pinned sources."""
import json,hashlib,argparse
from pathlib import Path
from urllib.request import urlopen
def verify(fetch=False):
    root=Path('source')
    root.mkdir(exist_ok=True)
    for name,r in json.loads(Path('reports/sources.json').read_text()).items():
        dest=root/name
        if dest.exists():
            b=dest.read_bytes()
        elif fetch:
            with urlopen(r['url'],timeout=90) as resp:
                b=resp.read(r['bytes']+1)
        else: raise FileNotFoundError(dest)
        if len(b)!=r['bytes'] or hashlib.sha256(b).hexdigest()!=r['sha256']:
            raise ValueError('SHA256/size mismatch: '+name)
        if not dest.exists():dest.write_bytes(b)
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--fetch',action='store_true')
    verify(cli.parse_args().fetch)
