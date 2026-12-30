"""Offline input checks. No fit, model invocation or terminal evaluation."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
base=Path(__file__).resolve().parent
def check():
    if sys.flags.optimize: raise SystemExit('Use plain python3.')
    d=json.loads((base/'MANIFEST.json').read_text(encoding='utf-8'))
    assert set(d['files'])=={'FIT.npz','DEV.npz','TRACK.md','GUIDE.md','verify.py'}
    for file,info in d['files'].items():
        p=base/file
        assert p.is_file() and not p.is_symlink()
        assert p.stat().st_size==info['bytes']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==info['sha256']
    seen=set()
    for name,n,k in [('FIT',13848,12),('DEV',6540,6)]:
        with np.load(base/(name+'.npz'),allow_pickle=False) as a:
            assert sorted(a.files)==['alt','block','ref','y']
            ref,alt,y,block=(a[q] for q in ('ref','alt','y','block'))
            assert ref.shape==(n,5994) and alt.shape==block.shape==y.shape==(n,)
            assert all(x.dtype==np.uint8 for x in (ref,alt,y,block))
            assert ref.max()<=3 and alt.max()<=3 and np.all(ref[:,2997]!=alt)
            assert set(np.unique(y))=={0,1}
            groups=set(np.unique(block))
            assert len(groups)==k and seen.isdisjoint(groups)
            seen.update(groups)
            print(f'{name}  n={n}  groups={k}  width={ref.shape[1]}  OK')
    print(d['protocol'],d['track'],'input validation passed')
if __name__=='__main__': check()
