"""S1 aggregate-only readout gate after assignment. Never reports test record identities."""
from assign import *
sys.path.insert(0,'scripts')
from stats import correlation, interaction_table, dump
S=5817203;N=10000
def aggregate(ref,metric):
 # The sampling unit is a reference or entire structural cluster. A sampled cluster contributes all its backgrounds.
 y=ref[['cluster',metric]].dropna()
 if y.empty:return {'mean':None,'references':0,'clusters':0}
 a={'mean':y[metric].mean(),'references':len(y),'clusters':y.cluster.nunique()}
 for key in ['ref','cluster']:
  sums=y[metric].to_numpy();num=np.ones(len(y))
  if key=='cluster':
   z=y.groupby('cluster')[metric].agg(['sum','size'])
   sums=z['sum'].to_numpy();num=z['size'].to_numpy()
  if len(sums)<2:continue
  ix=np.random.default_rng(S).integers(len(sums),size=(N,len(sums)))
  b=sums[ix].sum(1)/num[ix].sum(1)
  a[key+'_ci95']=np.quantile(b,[.025,.975]).tolist()
  if key=='cluster':a['leave_cluster_out_minmax']=[float(fn((sums.sum()-sums)/(num.sum()-num))) for fn in [np.min,np.max]]
 return a
def block_row(z):
 t=z.t.to_numpy();c=z.c.to_numpy();same=(np.sign(t)==np.sign(c))
 both=(z.tok&z.cok).to_numpy()
 def val(x,m):return x[m].mean() if m.any() else np.nan
 return dict(rho=correlation(t,c),pearson=correlation(t,c,False),mae=np.mean(abs(t-c)),zero_I_MAE=z.g.abs().mean(),all_sign=same.mean(),t_sign=val(same,z.tok.to_numpy()),c_sign=val(same,z.cok.to_numpy()),both_sign=val(same,both),
  both_positive_t=val(t>0,both),both_positive_c=val(c>0,both),
  t_pos_recall=val(same,both&(t>0)),t_neg_recall=val(same,both&(t<0)),c_pos_recall=val(same,both&(c>0)),c_neg_recall=val(same,both&(c<0)),
  always_plus_g=val(z.g.to_numpy()>0,z.gok.to_numpy()),always_minus_g=val(z.g.to_numpy()<0,z.gok.to_numpy()))
def assess(z):
 metrics=pd.DataFrame([dict(ref=r,cluster=c,**block_row(d)) for (r,c,_),d in z.groupby(['ref','cluster','block'],sort=True)])
 rr=metrics.groupby(['ref','cluster']).mean().reset_index('cluster')
 for k in 'tc':rr[k+'_balanced']=(rr[k+'_pos_recall']+rr[k+'_neg_recall'])/2
 both=z[z.tok&z.cok];pos=both[(both.t>0)&(both.c>0)];neg=both[(both.t<0)&(both.c<0)]
 q={'references':z.ref.nunique(),'blocks':z.block.nunique(),'clusters':z.cluster.nunique(),'cycles':len(z),'joint':len(both),'refs_ge3':int((both.groupby('ref').size()>=3).sum()),
 'joint_pos':len(pos),'joint_neg':len(neg),'joint_pos_refs':pos.ref.nunique(),'joint_neg_refs':neg.ref.nunique(),
 'pooled_joint_sign':float((np.sign(both.t)==np.sign(both.c)).mean()),'pooled_T_positive':(both.t>0).mean(),'pooled_C_positive':(both.c>0).mean(),
 'pooled_rho':correlation(z.t,z.c),'pooled_mae':abs(z.t-z.c).mean(),'joint_by_t_first':z.tok.sum(),'joint_by_c_first':z.cok.sum(),'combined_resolvable':z.gok.sum(),
 'summary':{k:aggregate(rr,k) for k in rr.columns if k!='cluster'}}
 return q
def main():
 a=json.load(open('report2/assignment.json'))
 for k,s in a['locked_sha256'].items():assert sha((ROOT/(k+'.csv')).read_bytes())==s
 md=pd.read_csv('work/both_measured.csv.gz')
 cy=pd.read_csv(ROOT/'cycles.csv'); allobs=interaction_table(md,cy)
 inner=set(pd.read_csv('work/inner_cycles.csv.gz',usecols=['ab']).ab)
 narrow=allobs[(allobs.split=='test')&allobs.ab.isin(inner)]
 narrow=narrow[narrow.groupby('block').ab.transform('size')>=20]
 q={k:assess(g) for k,g in allobs.groupby('split')}
 q['test_narrow']=assess(narrow)
 d,t,j=q['dev'],q['test'],q['test_narrow']
 def screen(k,m,l):
  y=t['summary'][k]
  return y.get('mean') is not None and y['mean']>=m and min(y.get(f+'_ci95',[-2])[0] for f in ['ref','cluster'])>l
 criteria={'population':a['population']['references']>=22 and a['population']['blocks']>=50 and len(cy)>=2000,'full_disjoint':not any(a['disjoint'].values()),'dev_joint':d['joint']>=100 and min(d['joint_pos'],d['joint_neg'])>=20,'dev_rho':d['summary']['rho']['mean']>=.30,
 'test_joint':t['joint']>=100 and t['refs_ge3']>=12,'test_direction_coverage':min(t['joint_pos'],t['joint_neg'])>=20 and min(t['joint_pos_refs'],t['joint_neg_refs'])>=3,'test_rho':screen('rho',.30,.15),'test_joint_sign':screen('both_sign',.75,.60),'test_t_sign':screen('t_sign',.60,.50),'test_c_sign':screen('c_sign',.60,.50),
 'test_narrow':j['references']>=12 and j['summary']['rho']['mean']>.15}
 for name in ['fit','dev','test','test_narrow']:
  print(name,{k:v for k,v in q[name].items() if k!='summary'})
  print({k:tuple(np.round([v['mean'],*v['ref_ci95'],*v['cluster_ci95']],4).tolist()) for k,v in q[name]['summary'].items() if k in ['rho','both_sign','t_sign','c_sign','t_balanced','c_balanced','always_plus_g']})
 print(criteria)
 dump(q,'report2/reliability.json')
 verdict={'v1':'HOLD','S1_readout_gate':('PASS' if all(criteria.values()) else 'HOLD'),'criteria':criteria,'author_run':False,'test_predictions_scored':False}
 dump(verdict,'report2/gate.json')
 if not all(criteria.values()):sys.exit(3)
if __name__=='__main__':main()
