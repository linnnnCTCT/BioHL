"""Prespecified energies. A term is shared across all structures bearing that physical environment."""
from collections import Counter
from states import RT
import math
import numpy as np
from scipy import sparse
# short name, energy modules (space-separated), observation map, comparison, focus
specs={
'R':('local replica','','direct','Rich88','all'),
'Scale':('K88 scale + origin','','direct','K88_ref','all'),
'01':('outer boundary','outer','direct','R','I1'),
'02':('cap boundary','inner','direct','R','I1'),
'03':('hinge lever','lever','direct','R','multi'),
'04':('GC first moment','moment','direct','R','P'),
'05':('broken transmission','transmit','direct','R','I1'),
'06':('isolated nucleus','single','direct','R','I1'),
'07':('shared strain','strain','direct','R','multi'),
'08':('sliding entropy','slide','direct','R','B2'),
'09':('weak contact','', 'soft','R','weak'),
'10':('intact helix','intact','direct','R','P'),
'11':('pre-response work','transmit','soft','09','I1'),
'12':('independent polarity','transmit moment','soft','11','P'),
'13':('defect transmission classes','classes','soft','11','GT'),
'14':('first interruption','first','soft','11','multi'),
'15':('separate GC leverage','transmit Q','soft','11','B2'),
'16':('boundary stacks','transmit edges','soft','11','B1'),
'17':('gap-end work','transmit ends','soft','11','GT'),
'18':('repeat translation','transmit repeat','soft','11','B2'),
'19':('end-reaching bulges','transmit reach','soft','11','B2'),
'20':('response width','transmit','width','11','weak'),
'21':('polarity beyond boundaries','transmit edges Q','soft','16','I1'),
'22':('oriented transmission','edges oriented','soft','16','I1'),
'23':('two arm potentials','edges arms','soft','16','B2'),
'24':('segment cooperativity','transmit edges segment','soft','16','multi'),
'C25':('exact endpoint control','transmit edges reach','soft','16','B2'),
'25':('wobble propagation','transmit edges reach wobble','soft','C25','B2'),
'26':('tandem interface','transmit edges faces','soft','16','I2'),
'27':('contact-specific screening','transmit edges screen','soft','16','I1'),
'28':('strain through flank','transmit edges relief','soft','16','GT'),
'29':('two-sided window','transmit edges','window','16','strong'),
'30':('end opening partition','transmit edges zipper','soft','16','d1'),
'C31':('direct GC imbalance','Q','direct','R','I1'),
'31':('GC imbalance only','Q','soft','09','I1'),
'32':('wobble counterterm','Q swing','soft','31','GT'),
'33':('single-count arms','capped','soft','31','multi'),
'34':('two arms and interfaces','edges arms reach wobble faces','soft','23','B2'),
'35':('extended arm stacking','edges arms reach wobble faces oriented','soft','34','I1'),
'36':('localized arm stacking','edges arms reach wobble faces relief','soft','34','GT'),
'37':('partial endpoint release','edges arms near wobble faces','soft','34','B2'),
'38':('stem GC curvature','edges arms reach wobble faces curve','soft','34','strong'),
'39':('finite segment transmission','edges shortarms reach wobble faces','soft','34','multi'),
'40':('screened arm transmission','edges arms reach wobble faces screen','soft','34','multi'),
'41':('bounded wobble displacement','capped localswing','soft','32','multi'),
'42':('curved localized arms','edges arms reach wobble faces relief curve','soft','36','strong'),
'43':('bulge-only transmission','edges arms reach wobble faces relief curve bend','soft','42','B2'),
'44':('finite arms and slip','edges shortarms near wobble faces relief curve bend','soft','43','multi'),
'45':('salt-response check','edges shortarms near wobble faces relief curve bend salt','soft','44','all'),
'46':('cap decoupling','edges shortarms near wobble faces relief curve bend capedge','soft','44','P')
}
def extra(h,modules):
    z=Counter()
    if not h.m:return z
    m=h.m
    if 'capedge' in modules and h.gaps and any(i==m-1 for i,v in h.steps):
        z['capedge',h.P[-2],h.P[-1]]+=1
    if 'curve' in modules:
        n=sum(h.gc);z['curve',]=n*(n-1)/2
    if 'capped' in modules and h.gaps:
        z['capped',]=sum(h.gc[:h.gaps[0].d])-sum(h.gc[h.gaps[-1].d:])
    if 'moment' in modules:z['moment',]=sum(g*(m+1-2*i)/m for i,g in enumerate(h.gc,1))
    if 'intact' in modules and not h.gaps:z['intact',]=sum(v for i,v in h.steps)
    if 'edges' in modules:
        for i,v in h.steps:
            if i==1:z['edges','out',h.P[i-1],h.P[i]]+=1
            if i==m-1:z['edges','in',h.P[i-1],h.P[i]]+=1
    if 'segment' in modules:
        chain=[0]+[w.d for w in h.gaps]+[m]
        g=[sum(h.gc[a:b]) for a,b in zip(chain,chain[1:])]
        z['segment','inside']=sum(k*(k-1)/2 for k in g)
        z['segment','across']=sum(k*sum(g[:i]) for i,k in enumerate(g))
    if 'zipper' in modules:
        cost=0.; Z=1.
        gaps={w.d for w in h.gaps}
        for k in range(1,m):
            if k not in gaps:cost+=1+h.gc[k-1]
            Z+=math.exp(-cost)
        z['zipper',]=RT*math.log(Z)
    for j,w in enumerate(h.gaps):
        d,e,x,y,kind,flank,q,travel=w
        gt=kind=='I1' and x+y in ('GT','TG')
        family='GT' if gt else 'B' if kind[0]=='B' else kind
        if 'localswing' in modules and gt:
            lower=0 if j==0 else h.gaps[j-1].d
            upper=m if j+1==len(h.gaps) else h.gaps[j+1].d
            z['localswing',]+=(d-lower)-(upper-d)
        if 'bend' in modules and kind[0]=='B':
            for i,v in h.steps:z['bend',h.P[i-1],h.P[i]]+=1 if i<d else -1
        if 'swing' in modules and gt:z['swing',]+=d-e
        if 'near' in modules and kind[0]=='B':
            for a,b,label in [(travel[0],d,'outer'),(travel[1],e,'cap')]:
                if a==b:z['near',label,kind]+=1
                if a==b-1:z['near',label,'short']+=1
        if 'shortarms' in modules:
            tag='GT' if gt else kind
            lower=0 if j==0 else h.gaps[j-1].d
            upper=m if j+1==len(h.gaps) else h.gaps[j+1].d
            z['arms',tag,'outerGC']+=sum(h.gc[lower:d])
            z['arms',tag,'innerGC']+=sum(h.gc[d:upper])
            for i,v in h.steps:
                if lower<i<upper:z['arms',tag,'outerSteps' if i<d else 'innerSteps']+=1
        if 'oriented' in modules:
            for i,v in h.steps:z['oriented',h.P[i-1],h.P[i]]+=1 if i<d else -1
        if 'arms' in modules:
            tag='GT' if gt else kind
            z['arms',tag,'outerGC']+=sum(h.gc[:d])
            z['arms',tag,'innerGC']+=sum(h.gc[d:])
            for i,v in h.steps:z['arms',tag,'outerSteps' if i<d else 'innerSteps']+=1
        if 'wobble' in modules and kind[0]=='B':
            strand=h.l if x else h.r
            other=h.r if x else h.l
            side=1 if x else -1
            for step,k,lim,face in [(-1,d-1,d,'outer'),(1,d,e,'cap')]:
                n=0
                for r in range(lim):
                    i=k+step*r
                    base=h.s[strand[i]-step*side*(len(x)+len(y))]
                    if base==h.s[strand[i]]:continue
                    if (base+h.s[other[i]]) in ('GT','TG'):n+=1
                    else:n=2;break
                if n==1:z['wobble',face]+=1
        if 'faces' in modules and kind=='I2':
            z['faces',x[0],y[-1],h.P[d-1]]+=1
            z['faces',y[0],x[-1],h.P[d][::-1]]+=1
        if 'screen' in modules and kind=='I1':
            z['screen',x,y,'outer']+=1/d
            z['screen',x,y,'cap']+=1/e
        if 'relief' in modules and kind=='I1':
            for i,v in h.steps:
                if abs(i-d)==1:z['relief',int(gt),'outer' if i<d else 'cap',h.P[i-1],h.P[i]]+=1
        if 'classes' in modules:z['classes',family]+=sum(v*(1 if i<d else -1) for i,v in h.steps)
        if 'first' in modules and j==0:z['first',]+=sum(v*(1 if i<d else -1) for i,v in h.steps)
        if 'Q' in modules:z['Q',]+=sum(h.gc[:d])-sum(h.gc[d:])
        if 'ends' in modules:
            z['ends',int(gt),'out']+=1/d
            z['ends',int(gt),'in']+=1/e
        if kind[0]=='B':
            if 'repeat' in modules:z['repeat',]-=RT*math.log1p(sum(k//(len(x)+len(y)) for k in travel))
            if 'reach' in modules:
                z['reach','outer']+=int(travel[0]==d)
                z['reach','cap']+=int(travel[1]==e)
        if kind=='I1':
            if 'outer' in modules:z['outer',]+=1/d
            if 'inner' in modules:z['inner',]-=1/e
        if 'lever' in modules:z['lever',]+=(len(x)+len(y))*.5*(e-d)/m
        if 'transmit' in modules:z['transmit',]+=sum(v*(1 if i<d else -1) for i,v in h.steps)
        if 'single' in modules:
            if d==1:z['single','outer']+=1
            if e==1:z['single','inner']+=1
            if j and d-h.gaps[j-1].d==1:z['single','between']+=1
        if 'strain' in modules and j:z['strain',]+=1/(d-h.gaps[j-1].d)
        if 'slide' in modules and kind[0]=='B':z['slide',]-=RT*math.log1p(q)
    return z
def make_rows(c,name):
    mods=set(specs[name][1].split())
    if name=='Scale':return [{('origin',):1.,('Kscale',):k} if h.m else {} for h,k in zip(c.rows,c.E['K88'])]
    out=[]
    for h in c.rows:
        t=h.rich.copy()
        t.update(extra(h,mods))
        if 'salt' in mods:
            i=len(out)
            t['salt',]=c.E['K88'][i]-c.E['g37'][i]
        out.append(t)
    return out
def design(c,name,keys=None):
    rows=make_rows(c,name)
    if keys is None:keys=sorted({k for t in rows for k,v in t.items() if v})
    idx={k:i for i,k in enumerate(keys)}
    data=[]; cols=[]; ptr=[0]; unseen=Counter()
    for row in rows:
        for k,v in row.items():
            if not v:continue
            if k not in idx:unseen[k[0]]+=1;continue
            data.append(float(v));cols.append(idx[k])
        ptr.append(len(data))
    x=sparse.csr_matrix((data,cols,ptr),shape=(len(rows),len(keys)))
    base=c.E['K88']
    return x,base,keys,unseen

# Exact leave-family-out fits. Removing capedge is 44; removing localswing is 33.
for parent,delete,focus in [
    ('46','edges','P'),('46','shortarms','I1'),('46','near','B2'),
    ('46','wobble','B2'),('46','faces','I2'),('46','relief','GT'),
    ('46','curve','strong'),('46','bend','B2'),('46','soft','weak'),
    ('41','capped','I1'),('41','soft','weak')]:
    m=' '.join(w for w in specs[parent][1].split() if w!=delete)
    specs['D'+parent+'_'+delete]=('remove '+delete,m,'direct' if delete=='soft' else 'soft',parent,focus)
for delete,replacement,focus in [('shortarms','arms','multi'),('near','reach','B2')]:
    specs['X46_'+replacement]=('substitute '+replacement,specs['46'][1].replace(delete,replacement),'soft','46',focus)
