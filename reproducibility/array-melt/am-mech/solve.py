"""Damped Gauss–Newton on the energy balance. Only the FIT driver passes observations."""
import numpy as np
from scipy import sparse,linalg
from scipy.special import expit
from states import RT
from models import specs,design
from collections import Counter
import math

def link(L,a,valid,mode,jac=False):
    if mode=='direct':return L,1.,[]
    if mode=='window':
        b,low=a
        w=expit((b-L)/RT)
        F=-RT*np.logaddexp(-L/RT,-b/RT)
        G=RT*np.logaddexp(F/RT,low/RT)
        u=expit((F-low)/RT)
        return np.where(valid,G,0.),w*u,[(1-w)*u*valid,(1-u)*valid]
    if mode=='width':
        T=RT*math.exp(float(np.clip(a[1],-30,30)))
        b=a[0]; w=expit((b-L)/T)
        G=-T*np.logaddexp(-L/T,-b/T)
        return np.where(valid,G,0.),w,[(1-w)*valid,(G-w*L-(1-w)*b)*valid]
    if mode=='soft':
        b=a[0]
        w=expit((b-L)/RT)
        G=-RT*np.logaddexp(-L/RT,-b/RT)
        return np.where(valid,G,0.),w,[(1-w)*valid]
    raise KeyError(mode)

def build(c,name,y):
    X,base,keys,_=design(c,name)
    mode=specs[name][2]
    b0=np.quantile(y,.99)
    a0=[] if mode=='direct' else [b0]
    if mode=='width':a0.append(0.)
    if mode=='window':a0.append(np.quantile(y,.01))
    P=X.shape[1]
    pen=np.r_[np.ones(P),np.zeros(len(a0))]
    if name=='Scale':pen[:]=0.
    target=y-base
    gram=(X.T@X).toarray()
    gram.flat[::P+1]+=pen[:P]
    v=linalg.solve(gram,X.T@target,assume_a='pos')
    u=np.r_[v,a0]
    def state(x):
        L=base+X@x[:P]
        g,w,j=link(L,x[P:],c.active,mode,True)
        r=g-y
        return (r@r+x@(pen*x)),r,w,j
    info=[]
    for i in range(80):
        obj,r,w,j=state(u)
        J=X if not j else sparse.hstack([X.multiply(w[:,None]),np.column_stack(j)],format='csr')
        grad=J.T@r+pen*u
        nr=float(np.max(np.abs(grad)/(1.+np.sqrt(J.power(2).sum(axis=0).A1))))
        info.append([float(obj),nr])
        if nr<1e-7:break
        A=(J.T@J).toarray()
        A.flat[::len(u)+1]+=pen+1.e-9
        step=linalg.solve(A,grad,assume_a='pos')
        f=1.
        while f>1.e-8 and state(u-f*step)[0]>obj-1.e-4*f*(grad@step):f*=.5
        if f<=1.e-8:break
        u-=f*step
        if np.max(abs(f*step))<1.e-9:break
    obj,r,w,j=state(u)
    if not np.isfinite(obj):raise ValueError('fit')
    return dict(name=name,mode=mode,keys=keys,theta=u[:P].tolist(),response=u[P:].tolist(),
                nfit=len(y),counts=dict(Counter(k[0] for k in keys)),penalty='1 per energy, response unpenalized, Scale unpenalized',
                history=info,objective=float(obj),gradient=nr)
def predict(c,fit):
    name=fit['name']
    X,base,keys,unseen=design(c,name,[tuple(k) for k in fit['keys']])
    L=base+X@np.array(fit['theta'])
    return link(L,fit['response'],c.active,fit['mode'])[0],unseen
