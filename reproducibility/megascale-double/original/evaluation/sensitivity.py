from score_all import *
def run():
 ev,yy,raw,meta=reveal()
 rel=[];views=[];dirt=[];diff=[]
 for k,z in read('report2/reliability.json').items():
  for m,u in z['summary'].items():
   rel.append(dict(panel=k,cycles=z['cycles'],blocks=z['blocks'],resolvable=z['combined_resolvable'],joint=z['joint'],joint_pos=z['joint_pos'],joint_neg=z['joint_neg'],metric=m,**extend(u)))
 clean(pd.DataFrame(rel),'reliability.csv')
 base={};alt={};rob={}
 for n in [*authors,'cal_A1','cal_B1','global_median','reference_median','zero','seq_separate_trees','constant_plus','constant_minus']:
  if n in authors or n=='seq_separate_trees':
   pr=numeric(W/read(spec)['predictions'][n]['file']);h=get_cycle(ev,yy,raw,pr)
   if n in authors:
    base[n]=h.copy()
    v=pr.set_index('uid').ddg_pred;l=yy.set_index('uid').ddg
    y=l.loc[h.index]-h.single1.map(l)-h.single2.map(l);p=v.loc[h.index]-h.single1.map(v)-h.single2.map(v)
    s,r=groupmetrics(h.assign(observed=y,predicted=p))
    alt[n]=r
    s,r=groupmetrics(h.assign(predicted=h.predicted.mask(h.predicted.abs()<=1e-12,0.)))
    rob[n]=r
  else:
   h=base['A0'].copy()
   if n.startswith('constant_'):
    h['predicted']=1 if n=='constant_plus' else -1
   else:h['predicted']=numeric(C/'fixed.csv').set_index('uid')[n]
  for op in ('g','t','c'):
   q=h.assign(observed=h[op])
   b,r=groupmetrics(q)
   for k in (['mae','rho','centered_mae','pearson','bias'] if not n.startswith('constant_') else []):
    views.append(dict(method=n,channel=op,metric=k,**extend(summarize(r,k))))
  if n.startswith('constant_') or n in [*authors,'zero']:
   for key,mask in [('all',h.combined|~h.combined),('combined',h.combined),('joint',h.joint),('concordant',h.joint&(np.sign(h.t)==np.sign(h.c)))]:
    g=h[mask].copy()
    if key=='concordant':g['observed']=g.t
    b,r=groupmetrics(g)
    for k in ['all_positive','all_negative','all_balanced','all_sign']:
     dirt.append(dict(method=n,channel=key,metric=k,**extend(summarize(r,k))))
 clean(pd.DataFrame(views),'readout_scores.csv')
 clean(pd.DataFrame(dirt),'direction_controls.csv')
 for what,tab in [('task_order',alt),('zero_tolerance',rob)]:
  for a,b in [('A1','A0'),('B1','B0'),('A1','B1')]:
   for m in ['mae','rho','all_balanced','combined_balanced','joint_balanced']:
    diff.append(dict(implementation=what,first=a,second=b,metric=m,**extend(summarize(tab[a],m,tab[b]))))
 clean(pd.DataFrame(diff),'sensitivity.csv')
 # Record numerical resolution of all development programs, retaining official scores unchanged.
 dv=csvtable(D/'dev.csv').set_index('uid');dv=dv[dv.pos2!='']
 sy=numeric(D/'feedback/dev.csv').set_index('uid').ddg
 dv['y']=sy.loc[dv.index]-dv.single1.map(sy)-dv.single2.map(sy)
 scores=numeric(W/'logs/development.csv')
 result=[]
 for a in scores.itertuples():
  d=dv.copy()
  p=numeric(R/f'{a.arm}{a.trial:02d}_dev/pred.csv').set_index('uid').ddg_pred
  d['p']=p.loc[d.index]-d.single1.map(p)-d.single2.map(p)
  d['pr']=d.p.mask(d.p.abs()<=1e-12,0.)
  gr=d.groupby(['background','pos1','pos2'])
  ir=[]
  for (bg,_,_),t in gr:
   if np.ptp(t.p)>1e-12:ir.append((bg,correlation(t.y,t.p)))
  rho=None if not ir else pd.DataFrame(ir).groupby(0)[1].mean().mean()
  result.append(dict(arm=a.arm,trial=a.trial,resolved_blocks=len(ir),resolved_rho=rho,near_zero_1e12=(d.p.abs()<=1e-12).sum(),positive_fraction=(d.pr>0).mean(),negative_fraction=(d.pr<0).mean()))
 dev=scores.merge(pd.DataFrame(result),on=['arm','trial'],validate='one_to_one')
 clean(dev,'development.csv')
 print('real constant development variants',dev.loc[dev.resolved_blocks==0,['arm','trial']].values.tolist())
 integ=read(W/'logs/fit_replay.json')
 clean(pd.DataFrame([dict(method=k,role=h,**v) for k,m in integ.items() for h,v in m.items()]),'fit_replay.csv')
 # No fitted calibration parameters are public.
 t=pd.read_csv(E/'calibration.csv');t=t[t.method.isin([*authors,'cal_A1','cal_B1'])].copy()
 clean(t.drop(columns=['weighted_intercept','within_slope','weighted_slope','predicted_mean']),'calibration.csv')
if __name__=='__main__':run()
