"""Fetch only pinned Echo of authors' chemical mapping files. No custom locations or external datasets."""
import hashlib, json, os, sys, csv, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
SOURCE=Path("private/source")
COMMIT=Path("private/commit").read_text().strip()
assert COMMIT=="3f68978c357f1158d681df59ee7a9d5b9bd2a4f2"
FILES={Path(x["path"]).name:x for x in json.load(open("private/tree.json"))}
def file(name):
    meta=FILES[name]
    path=meta["path"]
    assert not any(c in path for c in ("..",":","//")) and path[0]!="/"
    uri="https://raw.githubusercontent.com/eternagame/EternaBench/"+COMMIT+"/"+path
    dest=SOURCE/name
    data=dest.read_bytes() if dest.exists() else subprocess.run(["curl","--fail","--silent","--show-error","--max-time","90",uri],check=True,capture_output=True).stdout
    assert len(data)==meta["size"],(name,len(data),meta["size"])
    assert hashlib.sha1(b"blob %d\0"%len(data)+data).hexdigest()==meta["sha"],name
    if not dest.exists():
        dest.write_bytes(data)
    return dict(path=path,size=len(data),git_sha1=meta["sha"],sha256=hashlib.sha256(data).hexdigest())
def main():
    items=sorted(set(sys.argv[1:])|{f.name for f in SOURCE.iterdir() if f.is_file()})
    with ThreadPoolExecutor(3) as e:
        result=list(e.map(file,items))
    print('checked', len(result),'files',sum(v['size'] for v in result),'bytes')
    with open('public/sources.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]))
        w.writeheader()
        w.writerows(result)
if __name__=='__main__': main()
