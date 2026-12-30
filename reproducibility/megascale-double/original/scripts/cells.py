"""Exact observed substitutions and observed four-state matches. No new sequences."""
from collections import Counter
from pathlib import Path
import pandas as pd,numpy as np,duckdb as d,re,json,hashlib
from capacity import census
from audit import save
defs={'both':(-1.,5.,'gtc'),'inner':(-.5,4.5,'gtc'),'combined':(-1.,5.,'g')}
cols={'g':'deltaG','t':'deltaG_t','c':'deltaG_c'}
def make():
 x=d.sql("from 'work/allowed.parquet'").df()
 ref=pd.read_csv('work/refs.tsv',sep='\t',keep_default_na=False).set_index('ref')
 x['ref']=x.WT_name.str[:-4]
 codes=[];invalid=Counter()
 valid=set('ACDEFGHIKLMNPQRSTVWY')
 for r in x.itertuples():
  s=ref.at[r.ref,'seq'];v=r.aa_seq;tag=r.mut_type
  def check():
   if len(s)!=len(v) or not set(v)<=valid:return 'bad_alphabet_or_length'
   if tag=='wt':return 'wt' if v==s else 'reference_mismatch'
   muts=tag.split(':');diff=sorted(j for j,(u,w) in enumerate(zip(s,v),1) if u!=w)
   if len(muts)!=len(diff):return 'no_change_or_other_background'
   ps={}
   for mut in muts:
    p=int(mut[1:-1])
    if p not in diff or mut!=s[p-1]+str(p)+v[p-1] or p in ps:return 'mutation_mismatch'
    ps[p]=mut
   return ':'.join(ps[p] for p in diff)
  code=check()
  if code in {'bad_alphabet_or_length','no_change_or_other_background','reference_mismatch','mutation_mismatch'}:invalid[code]+=1;codes.append(None)
  else:codes.append(code)
 stat={'initial':len(x),'excluded':dict(invalid)}
 x['code']=codes;x=x[x.code.notna()].copy()
 x['ddg']=pd.to_numeric(x.ddG_ML,errors='coerce')
 x['base']=np.isfinite(x.ddg)&np.isfinite(pd.to_numeric(x.dG_ML,errors='coerce'))&(x.raw_n==1)
 for c,s in [('t','trypsin'),('c','chymotrypsin')]:
  x['fit_ok_'+c]=np.isfinite(pd.to_numeric(x['log10_K50_'+s+'_ML'],errors='coerce'))&x['fitting_error_'+c].between(0,.25)
 for label,(l,h,chs) in defs.items():
  ok=x.base.copy()
  for c in chs:
   k=cols[c];mi=x[k+'_95CI_low'];mx=x[k+'_95CI_high'];width=x[k+'_95CI']
   ok &= (mi>l)&(mx<h)&(x[k]>=mi)&(x[k]<=mx)&width.between(0,.50)
   if c!='g':ok &= x['fit_ok_'+c]
  x[label]=ok
 key=['ref','code']
 assert x.groupby(key).aa_seq.nunique().max()==1
 assert x.groupby(['ref','aa_seq']).code.nunique().max()==1
 # Missing, censored or low-quality duplicates invalidate the entire cell.
 status=x.groupby(key)[list(defs)].all()
 y=x[x.base].drop_duplicates(key+['dna_hash']).copy()
 aa=y.groupby(key)
 cells=aa.agg(seq=('aa_seq','first'),n=('dna_hash','size'),spread=('deltaG',lambda v:np.ptp(v.to_numpy())),published=('ddg','median'))
 for c,k in cols.items():
  cells[c]=aa[k].median();cells[c+'l']=aa[k+'_95CI_low'].min();cells[c+'h']=aa[k+'_95CI_high'].max()
 cells=cells.join(status).reset_index()
 cells['mut_n']=np.where(cells.code=='wt',0,np.where(cells.code.str.contains(':'),2,1))
 for k in defs:
  cells[k] &= (cells.spread<=.5)&((cells.mut_n!=0)|((cells.g<4.75)&(cells.n>=3)))
 cells['uid']=[hashlib.sha256((i+'\t'+c).encode()).hexdigest()[:24] for i,c in zip(cells.ref,cells.code)]
 assert cells.uid.is_unique
 # Save private mapping with all experiment identifiers, never packaged.
 mapping=x[['ref','code','name','raw_name','WT_cluster','mut_type','pair_name','dna_hash','base',*defs]].merge(cells[key+['uid']],on=key,how='left')
 mapping.to_csv('work/lineage.tsv.gz',sep='\t',index=False)
 cells.to_csv('work/cells.csv.gz',index=False)
 stats={'raw':stat,'post_validation':len(x),'distinct_cells':len(status),'cells_numeric':len(cells),'nominal_double_valid':int(x.code.str.contains(':').sum()),'cell_duplication_n':int((cells.n>1).sum())}
 edges=pd.read_csv('work/edges.csv')
 for label in defs:
  cc=cells[cells[label]].copy()
  rows=[];wtr=[]
  for i,z in cc.groupby('ref'):
   z=z.set_index('code')
   if 'wt' not in z.index:continue
   v=z.uid.to_dict();singles=sum(z.mut_n==1)
   cycles=[]
   for code in z[z.mut_n==2].index:
    a,b=code.split(':')
    if a not in v or b not in v:continue
    p,q=[int(m[1:-1]) for m in [a,b]]
    assert p<q
    cycles.append((i,i+'_'+str(p)+'_'+str(q),p,q,v['wt'],v[a],v[b],v[code]))
   if len(cycles)<20 or singles<50:continue
   rows.extend(cycles)
   wtr.append(i)
  cycles=pd.DataFrame(rows,columns=['ref','block','p','q','wt','a','b','ab'])
  cc=cc[cc.ref.isin(wtr)&((cc.mut_n!=2)|cc.uid.isin(cycles.ab))].copy()
  assert set(cycles.ab)==set(cc[cc.mut_n==2].uid) and cycles.ab.is_unique
  cc.to_csv('work/'+label+'_measured.csv.gz',index=False)
  cycles.to_csv('work/'+label+'_cycles.csv.gz',index=False)
  stats[label]={'wt_pass':int((cells[label]&(cells.mut_n==0)).sum()),'refs':len(wtr),'complete':len(rows),'blocks':cycles.block.nunique(),'singles':int((cc.mut_n==1).sum()),'all_four_unique_cells':len(set(cycles[['wt','a','b','ab']].to_numpy().ravel())),'graph':census(wtr,edges)}
  print(label,stats[label],flush=True)
 wt=y[(y.code=='wt')&y.ref.isin(pd.read_csv('work/both_cycles.csv.gz').ref)]
 stats['WT_repeat_n']=len(wt)
 for k in cols.values():
  med=wt.groupby('ref')[k].transform('median')
  stats['repeat_'+k]={'median_abs_deviation':(wt[k]-med).abs().median(),'median_range':wt.groupby('ref')[k].apply(lambda x:np.ptp(x)).median(),'p95_abs_deviation':(wt[k]-med).abs().quantile(.95)}
 stats['wt_offset_original_vs_canonical_abs_q50_q95_max']=wt.groupby('ref').ddg.median().abs().quantile([.5,.95,1]).tolist()
 save(stats,'report/quality.json')
if __name__=='__main__':make()
