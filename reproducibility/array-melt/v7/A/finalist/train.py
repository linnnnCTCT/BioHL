"""Estimate all assets from fit.csv and fit_labels.csv only."""
import csv,sys,json,itertools
from pathlib import Path
from collections import Counter
import numpy as np
from scipy import sparse
from scipy.linalg import solve
from scipy.sparse.linalg import spsolve

def read_fit(root):
    with (root/'feedback/fit_labels.csv').open(newline='') as f:
        reader=csv.reader(f)
        assert next(reader)==["id","dg37","dh","tm"]
        y={k:tuple(map(float,v)) for k,*v in reader}
    with (root/'fit.csv').open(newline='') as f:
        reader=csv.reader(f)
        assert next(reader)==["id","sequence","structure"]
        example=list(reader)
    assert len(example)==len(y)==24979
    assert set(k for k,s,d in example)==y.keys()
    return [(s,d) for k,s,d in example],np.array([y[k] for k,s,d in example])

def matrix(examples,recipe,feature_fn):
    names,rows,cols,values={},[],[],[]
    blocks=frozenset(recipe["blocks"])
    for i,(s,d) in enumerate(examples):
        for k,t in feature_fn(s,d,blocks).items():
            if k not in names:names[k]=len(names)
            rows.append(i)
            cols.append(names[k])
            values.append(t)
    X=sparse.csr_matrix((np.asarray(values,dtype=float),(rows,cols)),shape=(len(examples),len(names)))
    support=X.getnnz(axis=0)
    keep=sorted([k for k,j in names.items() if support[j]>=recipe.get('minimum',5)])
    return X[:,[names[k] for k in keep]].tocsr(),keep

def targets(Y,recipe):
    mode=recipe.get("target","direct")
    if mode=="distribution":return (Y[:,0:1]<=np.array(recipe["thresholds"])).astype(float)
    if mode=="sideRoot":
        assert np.all(Y[:,1]<0)
        return np.column_stack((Y[:,1],Y[:,2],np.sqrt(-Y[:,1])))
    if mode=="asinh":return np.arcsinh(Y[:,0:1]/0.60)
    if mode=="entropy":return np.column_stack((Y[:,1]/(273.15+Y[:,2]),Y[:,2]))
    if mode=="aux":return Y[:,1:3]
    return Y[:,0:1]

def penalties(keys,recipe):
    by=recipe.get("classPenalty",{})
    return np.array([1.e-7 if k=='bias:' else by.get(k.split(':')[0],recipe['penalty']) for k in keys])

def fit_system(X,Y,keys,recipe):
    if recipe.get('splitPenalty'):
        return np.column_stack([fit_system(X,Y[:,k:k+1],keys,dict(recipe,splitPenalty=False,penalty=l))
                                for k,l in enumerate(recipe['splitPenalty'])])
    A=(X.T@X).tocsc()
    A.setdiag(A.diagonal()+penalties(keys,recipe))
    B=X.T@Y
    if len(keys)<3700:
        return solve(A.toarray(),B,assume_a='pos',check_finite=True)
    return np.asarray(spsolve(A,B)).reshape(len(keys),-1)

def train(root,dest):
    sys.path.insert(0,str(dest))
    import model
    recipe=json.loads((dest/"recipe.json").read_text())
    examples,Y=read_fit(root)
    X,keys=matrix(examples,recipe,model.features)
    B=fit_system(X,targets(Y,recipe),keys,recipe)
    assert B.ndim==2 and np.isfinite(B).all()
    state={"outputs":B.shape[1],"coefficients":dict(zip(keys,B.tolist()))}
    with (dest/"coefficients.json").open("x") as f:json.dump(state,f,separators=(',',':'),allow_nan=False)
    print(json.dumps(dict(fit_n=len(Y),terms=len(keys),outputs=B.shape[1],nnz=X.nnz)))

if __name__=='__main__':
    train(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
