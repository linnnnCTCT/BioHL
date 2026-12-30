"""Public immutable measurement snapshot. Never sends local inputs or identifiers."""
import requests,json,hashlib,sys,concurrent.futures
from pathlib import Path
base="https://huggingface.co/"
repo="datasets/RosettaCommons/MegaScale"
info=json.loads(Path('raw/hf.json').read_text())
def get(f):
    r=f['rfilename'];p=Path('raw') / (r.split('/')[0]+'_'+r.split('/')[-1])
    def verify(path):return path.exists() and path.stat().st_size==f['size'] and hashlib.file_digest(path.open('rb'),'sha256').hexdigest()==f['lfs']['sha256']
    if not verify(p):
        with requests.get(base+repo+'/resolve/'+info['sha']+'/'+r,stream=True,timeout=120) as data:
            print(r, data.status_code, data.headers.get('Content-Length'),flush=True)
            if data.status_code!=200:
                print(data.text[:250]);return False
            with p.open('wb') as fh:
                for buf in data.iter_content(1024*256):fh.write(buf)
    print('verified', p.name,verify(p),p.stat().st_size,flush=True)
    return verify(p)
with concurrent.futures.ThreadPoolExecutor(3) as executor:
    checks=list(executor.map(get,[f for f in info['siblings'] if f['rfilename'].split('/')[0] in (sys.argv[1:] or ['dataset3','dataset2','dataset1','AlphaFold_model_PDBs'])]))
assert len(checks) and all(checks)
