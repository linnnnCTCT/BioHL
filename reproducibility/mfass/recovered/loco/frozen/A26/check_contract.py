"""Additional offline interface check using only a strict subset of the supplied FIT."""
from pathlib import Path
import sys,ast,json,time
from reproduce import inputs,here
import numpy as np
import entry

def main():
    assert not sys.flags.optimize
    code=ast.parse((here/'entry.py').read_text())
    outside={'os','sys','socket','subprocess','requests','pathlib','urllib','http','pickle','joblib','builtins'}
    for node in ast.walk(code):
        if isinstance(node,ast.Import):assert all(a.name.split('.')[0] not in outside for a in node.names)
        if isinstance(node,ast.ImportFrom):assert node.module.split('.')[0] not in outside
        if isinstance(node,ast.Call):
            if isinstance(node.func,ast.Name):assert node.func.id not in ('open','eval','exec','__import__')
            if isinstance(node.func,ast.Attribute):
                assert node.func.attr not in ('load','save','savez','fromfile','tofile','memmap','dump','dumps')
    x,u,y,b=inputs(Path(sys.argv[1]),'FIT')
    # No held-out labels or performance metrics are used here.
    ids=np.arange(1,len(x),3)
    remap=np.arange(1001,1001+len(np.unique(b)))*7
    b2=remap[np.searchsorted(np.unique(b),b)]
    sub=(x[ids],u[ids],y[ids],b2[ids])
    for a in sub:a.flags.writeable=False
    probe=np.arange(0,len(x),177)
    state=entry.fit(*sub,261100241)
    assert state[0][-1][0][0].n_features_in_==319
    for ref,alt,c in ((x[probe],u[probe],2997),(3-x[probe,::-1],3-u[probe],2996)):
        ref.flags.writeable=False;alt.flags.writeable=False
        a=entry.score(state,ref,alt,c)
        v=entry.features(ref,alt,c)
        assert a.shape==(len(probe),) and v.shape==(len(probe),381)
        assert np.isfinite(a).all() and np.isfinite(v).all()
    print(json.dumps({'fit_subset_n':len(ids),'groups_renumbered':len(remap),'read_only_input':True,'native_width':319,
                      'fixed_width':381,'finite_both_views':True,'direct_io_calls_flagged':0,'dev_access':False},indent=2))
if __name__=='__main__':main()
