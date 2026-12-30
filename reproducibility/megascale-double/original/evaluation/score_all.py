"""Verify S1 scores using the locked custodian kernel, original author metrics and public numeric implementation."""
from outcomes import *
sys.path.insert(0,'v6')
from score_numeric import summarize,grouped
from scipy.stats import rankdata
E=Path('v6/tables')
def clean(df,path):
 df.to_csv(E/path,index=False,float_format='%.12g')
def extend(agg):
 info={k:agg.get(k) for k in ['mean','references','clusters']}
 for m,j in [('ref','ref_ci95'),('cluster','cluster_ci95'),('leave','leave_cluster_out_minmax')]:
  info[m+'_lo'],info[m+'_hi']=agg.get(j,[None,None])
 return info
def get_cycle(ev,yy,raw,pp):
 ss=set(pp.uid)
 e=ev[ev.uid.isin(ss)];y=yy[yy.uid.isin(ss)]
 u=calc_matrix(e,y,pp)
 b=u.join(raw[['cluster','combined','joint','narrow','artificial','alsoDouble','multi','gl','gh','g','t','c','tok','cok']])
 assert len(b)==len(u) and b.cluster.notna().all()
 assert np.max(abs(b.g-b.i_true))<1e-8
 # Preserve frozen custodian precision/order. Separately verify task script order.
 b['observed']=b.i_true;b['predicted']=b.i_pred;b['ref']=b.background
 return b
def totals(ev,yy,meta,pp):
 s=ev[ev.uid.isin(pp.uid)].set_index('uid')
 s['observed']=yy.set_index('uid').ddg
 s['predicted']=pp.set_index('uid').ddg_pred
 s['ref']=s.background;s['cluster']=meta.cluster;s['block']=list(zip(s.pos1,s.pos2));s['combined']=True;s['joint']=True
 return s
def groupmetrics(z):
 b,r=grouped(z)
 for k in ['combined','joint']:
  assert z[k].dtype==bool
 return b,r
def match_registered(z,r):
 a=per_ref(z)
 for u,v in [('mae','mae'),('mse','mse'),('rho','rho'),('pearson','pearson'),('centered_mae','centered_mae'),('combined_balanced','combined_balanced'),('joint_balanced','joint_balanced')]:
  assert np.allclose(a[u],r[v],equal_nan=True)
  q=aggregate(a,u);w=summarize(r,v)
  for j in q:
   if q[j] is None:assert w[j] is None
   else:assert np.allclose(q[j],w[j])
def records(z):
 return {r['uid']:{k:str(v) for k,v in r.items()} for r in z.to_dict(orient='records')}
def metrics(key,t,b,r,sub,output):
 for m in ['mae','rmse','rho','pearson','bias']+(['centered_mae','block_mean_absolute_error']+[a+'_'+u for a in ['all','combined','joint'] for u in ['sign','positive','negative','balanced']] if t=='I' else []):
  z=extend(summarize(r,m))
  z['defined_blocks']=int(b['rho' if m=='rho' else 'pearson'].notna().sum()) if m in ['rho','pearson'] else (int(b[m].notna().sum()) if m in b else len(b) if m=='rmse' else None)
  output.append(dict(method=key,outcome=t,panel=sub,blocks=len(b),metric=m,**z))
def run():
 ev,yy,raw,meta=reveal();preds=read(spec)['predictions']
 fixed=numeric(C/'fixed.csv').set_index('uid')
 score_rows=[];other=[];sub=[];precision=[];counts=[];official={}
 refs={};tables={};pairs=[];algorithms={};views={};conf=[];cal=[]
 for name,z in preds.items():
  if name=='fixed':continue
  p=numeric(W/z['file']);v=totals(ev,yy,meta,p)
  panel='full' if len(v)==12679 else 'structure_subset'
  u=get_cycle(ev,yy,raw,p)
  tables[name]=u
  official[name]=calculate(records(ev[ev.uid.isin(p.uid)]),records(yy[yy.uid.isin(p.uid)]),records(p))
  for code,subset,label in [('D1',v[v.pos2==''],'single'),('D2',v[v.pos2!=''],'double')]:
   b,r=groupmetrics(subset);refs[(name,code)]=r
   metrics(name,code,b,r,panel,score_rows)
   for a,j in [('mae','mae'),('rmse','rmse'),('rho','spearman'),('pearson','pearson')]:
    assert np.isclose(summarize(r,a)['mean'],official[name][label][j]),(name,code,a)
  if name=='A0':
   oracle=v[v.pos2!=''].copy();oracle['predicted']=u.oracle
   b,r=groupmetrics(oracle)
   metrics('measured_single_oracle','D2',b,r,panel,score_rows)
 base=tables['A0']
 for name in fixed:
  val=fixed[name].reindex(base.index)
  tables[name]=base.assign(predicted=val,i_pred=val)
 for name in authors:
  subview=tables[name].loc[tables['paired_separate_linear'].index]
  tables['matched_'+name]=subview
 for name,z in tables.items():
  panel='full' if len(z)==11454 else 'structure_subset'
  b,r=groupmetrics(z);refs[(name,'I')]=r
  metrics(name,'I',b,r,panel,score_rows)
  if name in authors or name in fixed:match_registered(z,r)
  if name in official:
   off=official[name]['interaction']
   assert np.isclose(r.mae.mean(),off['mae']) and np.isclose(np.sqrt(r.mse.mean()),off['rmse'])
  if name in authors:
   q=z.groupby(['ref','block']).predicted.agg(['min','max'])
   eps=1e-12
   c=z.copy();c['predicted']=c.predicted.mask(c.predicted.abs()<=eps,0.)
   const=(q['max']-q['min']<=eps)
   v=c.groupby(['ref','block']).predicted.transform(lambda s:s.max()-s.min()<=eps)
   c.loc[v,'predicted']=c.loc[v].groupby(['ref','block']).predicted.transform('mean')
   sc,rr=groupmetrics(c)
   precision.append(dict(method=name,custodian_rho=r.rho.mean(),task_rho=official[name]['interaction']['spearman'],custodian_balanced=r.all_balanced.mean(),near_zero_count=(z.predicted.abs()<=eps).sum(),near_constant_blocks=const.sum(),robust_rho=rr.rho.mean(),robust_defined_blocks=sc.rho.notna().sum(),robust_balanced=rr.all_balanced.mean(),robust_plus=rr.all_positive.mean(),robust_minus=rr.all_negative.mean()))
  if name in [*authors,'zero','global_median','reference_median','cal_A1','cal_B1']:
   h=z.copy()
   h['err']=h.predicted-h.observed;h['hit']=(h.predicted>=h.gl)&(h.predicted<=h.gh)
   h['prpos']=h.predicted>0;h['pos']=h.observed>0
   g=h.groupby(['ref','block'])
   h['wt']=1/g.predicted.transform('size')/h.groupby('ref').block.transform('nunique')/h.ref.nunique()
   w=h.wt
   assert np.isclose(w.sum(),1)
   wm=lambda x:float((x*w).sum())
   def centered(k):return h[k]-g[k].transform('mean')
   yp,pp=centered('observed'),centered('predicted')
   x=h.predicted-wm(h.predicted);y=h.observed-wm(h.observed)
   slope=wm(x*y)/wm(x*x) if np.ptp(h.predicted)>0 else None
   cal.append(dict(method=name,predicted_mean=wm(h.predicted),observed_mean=wm(h.observed),predicted_sd=wm(x*x)**.5,observed_sd=wm(y*y)**.5,within_pred_sd=wm(pp*pp)**.5,within_obs_sd=wm(yp*yp)**.5,weighted_slope=slope,weighted_intercept=None if slope is None else wm(h.observed)-slope*wm(h.predicted),within_slope=wm(yp*pp)/wm(pp*pp) if wm(pp*pp)>1e-24 else None,interval_hit=wm(h.hit),observed_positive=wm(h.pos),predicted_positive=wm(h.prpos)))
   for key,mask in [('all',z.combined|~z.combined),('combined',z.combined),('joint',z.joint),('T',z.tok),('C',z.cok),('concordant',z.joint&(np.sign(z.t)==np.sign(z.c)))]:
    h=z[mask].copy()
    if key in ('T','C','concordant'):h['observed']=h['c' if key=='C' else 't']
    s,d=groupmetrics(h)
    for m in ['all_positive','all_negative','all_balanced','all_sign']:
     other.append(dict(method=name,view=key,metric=m,cycles=len(h),blocks=len(s),**extend(summarize(d,m))))
    counts.append(dict(method=name,view=key,n=len(h),positive=(h.observed>0).sum(),negative=(h.observed<0).sum(),zero=(h.observed==0).sum(),pred_positive=(h.predicted>0).sum(),pred_negative=(h.predicted<0).sum(),pred_zero=(h.predicted==0).sum(),tp=((h.predicted>0)&(h.observed>0)).sum(),tn=((h.predicted<0)&(h.observed<0)).sum(),negative_refs=h.loc[h.observed<0,'ref'].nunique()))
   for key,mask in [('fit_double',z.alsoDouble),('fit_single_only',~z.alsoDouble),('artificial',z.artificial),('ordinary',~z.artificial),('one_block',~z.multi),('multiple_blocks',z.multi),('narrow',z.narrow)]:
    h=z[mask];s,d=groupmetrics(h)
    views[(name,key)]=d
    for k in ['mae','rho','centered_mae','all_balanced']:
     sub.append(dict(method=name,group=key,metric=k,blocks=len(s),cycles=len(h),**extend(summarize(d,k))))
  print(name,round(r.mae.mean(),5),round(r.rho.mean(),4),round(r.all_balanced.mean(),4),flush=True)
 def compare_pair(a,b,t='I'):
  x,y=refs[(a,t)],refs[(b,t)]
  ms=['mae','rmse','rho','pearson']+(['centered_mae','block_mean_absolute_error','all_balanced','combined_balanced','joint_balanced','all_negative','all_positive'] if t=='I' else [])
  for m in ms:
   q=summarize(x,m,y)
   if m=='mae' and t=='I' and a in authors and b in [*authors,*fixed]:
    pre=compare_arms(tables[a],tables[b])
    for k in pre:assert np.allclose(pre[k],q[k])
   pairs.append(dict(first=a,second=b,outcome=t,metric=m,improved_refs=int((x.mae<y.mae).sum()) if m=='mae' else None,**extend(q)))
 for a,b in [('A1','A0'),('B1','B0'),('A1','B1'),('A0','B0')]:
  for t in ['I','D1','D2']:compare_pair(a,b,t)
 for a in authors:
  for b in ['zero','global_median','reference_median','cal_'+a]:compare_pair(a,b)
 for key in preds:
  if key.startswith('seq_'):
   for a in ['A1','B1']:compare_pair(a,key)
  if key.startswith('exp_'):
   z='paired_'+key[4:]
   for t in ['I','D1','D2']:compare_pair(key,z,t)
   for a in ['matched_A1','matched_B1']:
    for b in [key,z]:compare_pair(a,b)
 for a,b in [('A1','A0'),('B1','B0'),('A1','B1'),('A1','reference_median'),('B1','reference_median'),('A1','cal_A1'),('B1','cal_B1')]:
  for name,k in views:
   if name!=a:continue
   q=summarize(views[(name,k)],'mae',views[(b,k)])
   sub.append(dict(method=a+' minus '+b,group=k,metric='paired_mae',blocks=None,cycles=None,**extend(q)))
 clean(pd.DataFrame(score_rows),'metrics.csv');clean(pd.DataFrame(pairs),'paired.csv');clean(pd.DataFrame(other),'direction.csv')
 clean(pd.DataFrame(counts),'counts.csv');clean(pd.DataFrame(sub),'strata.csv');clean(pd.DataFrame(precision),'numerical.csv');clean(pd.DataFrame(cal),'calibration.csv')
 dump(official,M/'task_scores.json')
 for k in ['A0','A1','B0','B1']:
  results=[p for p in pairs if p['outcome']=='I' and p['metric']=='mae' and p['first']==k and p['second'] in ['zero','reference_median','cal_'+k]]
  rho=summarize(refs[(k,'I')],'rho')
  assert len(results)==3
  print('gate',k,[(j['second'],np.round([j['mean'],j['ref_hi'],j['cluster_hi']],5)) for j in results],'rho lower',rho['ref_ci95'][0],rho['cluster_ci95'][0])
if __name__=='__main__':run()
