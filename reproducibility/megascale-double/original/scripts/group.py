"""Construct the reference-level union graph without loading any mutation outcomes."""
import pandas as pd,numpy as np,itertools,difflib,re,hashlib
from Bio.Align import PairwiseAligner,substitution_matrices
from tmtools import tm_align
from concurrent.futures import ProcessPoolExecutor
r=pd.read_csv('work/refs.tsv',sep='\t',keep_default_na=False).set_index('ref')
with np.load('work/coords.npz') as data:coord=dict(data)
def aligner(mode):
 a=PairwiseAligner(mode=mode)
 a.substitution_matrix=substitution_matrices.load('BLOSUM62')
 a.open_gap_score=-10;a.extend_gap_score=-.5
 return a
g,l=aligner('global'),aligner('local')
def metric(i):
 x,y=i
 a,b=r.loc[x],r.loc[y];s=a.seq;t=b.seq;reasons=[]
 def acc(z):return {k for k in z.db.split(' | ') if len(k)>=6}
 if a.family==b.family:reasons.append('family')
 if a.WT_cluster==b.WT_cluster:reasons.append('cluster')
 if acc(a)&acc(b):reasons.append('accession')
 glob=g.align(s,t)[0]
 gid=glob.counts().identities/min(len(s),len(t))
 loc=l.align(s,t)[0];ct=loc.counts()
 lid=ct.identities/(ct.identities+ct.mismatches)
 cv=min((v[-1,1]-v[0,0])/len(p) for v,p in zip(loc.aligned,[s,t]))
 exact=difflib.SequenceMatcher(None,s,t,autojunk=False).find_longest_match().size
 if gid>=.30 or (cv>=.70 and lid>=.30) or exact>=13:reasons.append('sequence')
 out={'a':x,'b':y,'gid':gid,'lid':lid,'local_cov':cv,'exact':exact}
 for typ in ('model','exp'):
  v=coord.get(typ+'_'+x);w=coord.get(typ+'_'+y)
  if v is None or w is None:continue
  lo=[];hi=[]
  for tm in (tm_align(v,w,s,t),tm_align(w,v,t,s)):
   u=sorted([tm.tm_norm_chain1,tm.tm_norm_chain2]);lo.append(u[0]);hi.append(u[1])
   if (u[0]>=.5 or (u[1]>=.55 and u[0]>=.45)) and typ not in reasons:reasons.append(typ)
  out[typ+'_min']=max(lo);out[typ+'_max']=max(hi)
 out['reasons']=','.join(reasons)
 return out
if __name__=='__main__':
 parent={x:x for x in r.index}
 def find(x):
  if parent[x]!=x:parent[x]=find(parent[x])
  return parent[x]
 with ProcessPoolExecutor(3) as pool:edges=pd.DataFrame(pool.map(metric,itertools.combinations(sorted(parent),2),chunksize=24))
 for e in edges.itertuples():
  if e.reasons:
   x,y=sorted([find(e.a),find(e.b)]);parent[y]=x
 edges['separate']=[find(a)!=find(b) for a,b in zip(edges.a,edges.b)]
 edges.to_csv('work/edges.csv',index=False)
 r['root']=[find(k) for k in r.index]
 r['group']=r.root.map({k:hashlib.sha256(('FOLD-V1'+','.join(sorted(v.index))).encode()).hexdigest() for k,v in r.groupby('root')})
 r[['group','family','WT_cluster']].to_csv('work/groups.csv')
 print(len(r),'references',r.group.nunique(),'components',sorted(r.groupby('group').size().tolist()))
 print('cross maxima',edges[edges.separate][['gid','exact','model_min','exp_min']].max().round(4).to_dict())
