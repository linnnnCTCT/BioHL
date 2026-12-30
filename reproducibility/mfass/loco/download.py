"""Download pinned originals from their publishers into an unstaged local cache."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import urllib.request
import tempfile

ROOT = Path(__file__).resolve().parent
SOURCES = json.loads((ROOT/'provenance/sources.json').read_text())

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def require(x, why):
    if not x:
        raise ValueError(why)

def obtain(folder, name, download=False):
    item = SOURCES[name]
    p = folder / ('hg19.2bit' if name == 'hg19' else name)
    if download and not p.exists():
        folder.mkdir(mode=0o700, parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=folder) as d:
            temp = Path(d)/'download'
            with urllib.request.urlopen(item['url'], timeout=180) as source, temp.open('xb') as dest:
                shutil.copyfileobj(source, dest, 1024*1024)
            require(digest(temp)==item['sha256'], 'Download integrity failure: '+name)
            temp.replace(p)
    require(p.is_file() and digest(p)==item['sha256'], 'Missing or mismatched original: '+name)
    return p

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--tables-only',action='store_true')
    args = parser.parse_args()
    for name in SOURCES:
        if name=='hg19' and args.tables_only:
            continue
        p = obtain(args.cache, name, download=True)
        print('Verified',p.name,p.stat().st_size,flush=True)
