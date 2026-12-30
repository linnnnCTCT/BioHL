"""Whole-batch metrics for registered development trials. No prediction method."""
import argparse,csv,math,json
from collections import defaultdict
from statistics import mean
def table(path):
 with open(path,encoding='utf-8',newline='') as f:
  rows=list(csv.DictReader(f))
 z={row['uid']:row for row in rows}
 if len(z)!=len(rows) or '' in z:raise ValueError('Duplicate or missing identifier')
 return z
def ranks(values):
 ids=sorted(range(len(values)),key=values.__getitem__);ans=[0.]*len(values);j=0
 while j<len(ids):
  k=j+1
  while k<len(ids) and values[ids[j]]==values[ids[k]]:k+=1
  for i in ids[j:k]:ans[i]=(j+k+1)/2
  j=k
 return ans
def corr(y,p,rank):
 if rank:y,p=ranks(y),ranks(p)
 if min(y)==max(y) or min(p)==max(p):return None
 a,b=mean(y),mean(p);ys=[v-a for v in y];ps=[v-b for v in p]
 return math.fsum(u*v for u,v in zip(ys,ps))/math.sqrt(math.fsum(v*v for v in ys)*math.fsum(v*v for v in ps))
def calculate(x,l,p):
 if not x or set(x)!=set(l) or set(p)!=set(x):raise ValueError('Must supply the complete batch')
 if any(set(t)!=set(['uid','ddg_pred']) for t in p.values()):raise ValueError('Unexpected columns')
 f={i:float(row['ddg_pred']) for i,row in p.items()};t={i:float(row['ddg']) for i,row in l.items()}
 if not all(math.isfinite(v) for v in [*t.values(),*f.values()]):raise ValueError('Nonfinite')
 values=defaultdict(lambda:defaultdict(list))
 for i,r in x.items():
  key=(r['background'],r['pos1'],r['pos2'])
  a,b=r['single1'],r['single2']
  values['double' if b else 'single'][key].append((t[i],f[i]))
  if b:values['interaction'][key].append((t[i]-t[a]-t[b],f[i]-f[a]-f[b]))
 result={}
 for k,blocks in values.items():
  ref=defaultdict(lambda:defaultdict(list));coverage=defaultdict(int)
  for (bg,_,_),z in sorted(blocks.items()):
   y,h=zip(*z)
   ref[bg]['mae'].append(mean(abs(v-w) for v,w in z))
   ref[bg]['mse'].append(mean((v-w)**2 for v,w in z))
   for key,rank in [('spearman',True),('pearson',False)]:
    u=corr(y,h,rank)
    if u is not None:ref[bg][key].append(u);coverage[key]+=1
  q={'blocks':len(blocks),'backgrounds':len(ref)}
  for key in ['mae','mse','spearman','pearson']:
   scores=[mean(u[key]) for u in ref.values() if u[key]]
   q[key]=mean(scores) if scores else None
  q['rmse']=math.sqrt(q.pop('mse'));q['defined_blocks']=dict(coverage)
  result[k]=q
 return result
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 for k in ['input','feedback','predictions']:parser.add_argument('--'+k,required=True)
 args=parser.parse_args();print(json.dumps(calculate(*[table(getattr(args,t)) for t in ('input','feedback','predictions')]),sort_keys=True,allow_nan=False))
