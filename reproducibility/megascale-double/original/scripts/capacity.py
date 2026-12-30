"""Feasibility upper bound only. No assignment, no label-dependent adjustment."""
import numpy as np,pandas as pd
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix
from collections import Counter
def census(refs,edges):
 ids=sorted(set(refs));idx={x:i for i,x in enumerate(ids)}
 sub=edges[edges.a.isin(ids)&edges.b.isin(ids)&edges.reasons.notna()]
 def components(pat):
  par={x:x for x in ids}
  def find(i):
   if i!=par[i]:par[i]=find(par[i])
   return par[i]
  for e in sub[sub.reasons.str.contains(pat)].itertuples():
   par[find(e.a)]=find(e.b)
  return sorted(Counter(find(x) for x in ids).values(),reverse=True)
 mat=np.zeros((len(sub),len(ids)))
 for j,e in enumerate(sub.itertuples()):mat[j,idx[e.a]]=mat[j,idx[e.b]]=1.
 opt=milp(-np.ones(len(ids)),integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(csr_matrix(mat),-np.inf,1),options={'mip_rel_gap':0.})
 assert opt.success
 return {'n':len(ids),'edge_count':len(sub),'family_only':len(components('family|cluster|accession')),'sequence_only':len(components('sequence')),'family_structure':len(components('family|cluster|accession|model|exp')),'sizes':components('.'),'max_nonadjacent_exact':round(-opt.fun),'dual_bound':round(-opt.mip_dual_bound)}
if __name__=='__main__':
 e=pd.read_csv('work/edges.csv')
 print(census(set(e.a)|set(e.b),e))
