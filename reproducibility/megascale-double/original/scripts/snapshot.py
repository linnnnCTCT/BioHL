"""Pin public provenance without exposing private eligibility or assignments."""
from pathlib import Path
import json,hashlib
from stats import dump
root=Path('raw')
meta=json.load(open(root/'hf.json'))
assert meta['sha']=='f27fb1f61a7e835a1c05aa7fd3c2ea9fbbdf8508'
files=[p for p in root.rglob('*') if p.is_file() and p.name not in {'zen.html','dpaper'}]
def element(p):
 return {'name':p.as_posix(),'size':p.stat().st_size,'sha256':hashlib.file_digest(p.open('rb'),'sha256').hexdigest()}
data=[element(p) for p in sorted(files)]
assert sum(f['name'].endswith('parquet') for f in data)==11
assert sum(f['name'].endswith('.cif.gz') for f in data)==143
dump(data,'work/private_sources.json')
pub=[f for f in data if not f['name'].endswith('.cif.gz')]
dump({'artifacts':pub,'n_cif':143,'all_source_inventory_sha256':element(Path('work/private_sources.json'))['sha256'],'public_table_bytes':sum(f['size'] for f in data if f['name'].endswith('.parquet'))},'report/manifest.json')
print('source manifest',len(data),'items',sum(f['size'] for f in data))
