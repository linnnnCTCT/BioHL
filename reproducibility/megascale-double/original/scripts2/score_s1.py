"""Custodian-only numeric metrics and fixed nulls, no author execution or data-loading endpoint."""
from collections import defaultdict
import math,numpy as np,pandas as pd
from reliability import aggregate,correlation
def calc_matrix(scores,truth,preds):
 # No truth can enter predictions or calibration through this operation. Only eligible complete tables are accepted.
 if not scores['uid'].is_unique or not truth.uid.is_unique or not preds.uid.is_unique:raise ValueError('duplicate')
 ids=set(scores.uid)
 if ids!=set(truth.uid) or ids!=set(preds.uid) or list(preds.columns)!=['uid','ddg_pred']:raise ValueError('coverage')
 p=preds.set_index('uid').ddg_pred.astype(float)
 if not np.isfinite(p).all():raise ValueError('nonfinite')
 s=scores.set_index('uid',drop=False)
 d=s[s.single1!=''].copy()
 if set(d.single1)|set(d.single2) != (set(d.single1)|set(d.single2)) & set(s[s.single1==''].index):raise ValueError('incomplete')
 for col in ('single1','single2'):
  if not (d[col].map(s.background)==d.background).all():raise ValueError('mismatched background')
 y=truth.set_index('uid').ddg
 d['sumhat']=d.single1.map(p)+d.single2.map(p)
 d['oracle']=d.single1.map(y)+d.single2.map(y)
 d['i_true']=y-d.oracle
 d['i_pred']=p-d.sumhat
 d['block']=list(zip(d.background,d.pos1,d.pos2))
 return d
def nulls(fit,trial):
 # Controls use only fit outcomes. Trial truth, trial double predictions and observed single labels are unavailable.
 s=fit.sumhat.to_numpy();y=fit.i_true.to_numpy();u=trial.sumhat.to_numpy()
 valid=np.isfinite(s)&np.isfinite(y)
 s,y=s[valid],y[valid]
 # Fitting records are a prediction replay of the frozen rule. No development refit.
 X=np.column_stack([np.ones_like(s),s,s**2])
 b=np.linalg.lstsq(X,y,rcond=None)[0]
 med=float(np.median(y));by_bg=fit.groupby('background').i_true.median()
 return pd.DataFrame({'zero':np.zeros_like(u),'global_median':med,'reference_median':trial.background.map(by_bg).fillna(med),
  'calibration':b[0]+b[1]*u+b[2]*u**2},index=trial.index)
def block_metrics(z):
 y=z.i_true.to_numpy();p=z.i_pred.to_numpy()
 def direction(m):
  return (np.sign(y[m])==np.sign(p[m])).mean() if np.any(m) else np.nan
 f=dict(mae=np.abs(y-p).mean(),mse=((y-p)**2).mean(),rho=correlation(y,p),pearson=correlation(y,p,False),
   centered_mae=np.abs((y-y.mean())-(p-p.mean())).mean(),oracle_D_mae=abs(y).mean())
 for tag in ['combined','joint']:
  mask=z[tag].to_numpy(bool)
  f[tag+'_sign']=direction(mask)
  f[tag+'_recall_positive']=direction(mask&(y>0))
  f[tag+'_recall_negative']=direction(mask&(y<0))
  f[tag+'_constant_plus']=float((y[mask]>0).mean()) if mask.any() else np.nan
  f[tag+'_constant_minus']=float((y[mask]<0).mean()) if mask.any() else np.nan
 return f
def per_ref(d):
 bm=pd.DataFrame([dict(ref=r,cluster=c,**block_metrics(z)) for (r,c,_),z in d.groupby(['background','cluster','block'])])
 rr=bm.groupby(['ref','cluster']).mean().reset_index('cluster')
 for tag in ['combined','joint']:
  rr[tag+'_balanced']=.5*(rr[tag+'_recall_positive']+rr[tag+'_recall_negative'])
 return rr
def compare(fit,trial):
 # trial has already passed the separately locked private record checks. Nothing here runs or writes a prediction program.
 if len(trial)==0:raise ValueError('no measurements')
 rr=per_ref(trial)
 results={k:aggregate(rr,k) for k in rr if k!='cluster'}
 for name,y in nulls(fit,trial[['background','sumhat']]).items():
  other=per_ref(trial.assign(i_pred=y))
  assert rr.index.equals(other.index) and rr.cluster.equals(other.cluster)
  t=rr[['cluster']].copy();t['difference']=rr.mae-other.mae
  results['paired_MAE_minus_'+name]=aggregate(t,'difference')
  results['control_MAE_'+name]=aggregate(other,'mae')
 return results
def compare_arms(first,second,metric='mae'):
 if set(first.index)!=set(second.index):raise ValueError('different experiments')
 a,b=per_ref(first),per_ref(second)
 if not a.index.equals(b.index) or not a.cluster.equals(b.cluster):raise ValueError('nonmatching groups')
 z=a[['cluster']].copy();z['difference']=a[metric]-b[metric]
 return aggregate(z,'difference')
if __name__=='__main__':
 # Purely numerical unit test, no experimental rows or author programs.
 test=pd.DataFrame({'uid':['s','v','t','x','y'],'background':'r','pos1':[1,1,2,1,1],'pos2':['','','',2,2],
  'single1':['','','','s','v'],'single2':['','','','t','t']})
 truth=pd.DataFrame({'uid':test.uid,'ddg':[1,2,3,6,4]})
 pred=truth.rename(columns={'ddg':'ddg_pred'})
 z=calc_matrix(test,truth,pred)
 assert list(z.i_pred)==[2,-1] and list(z.i_true)==[2,-1]
 z=z.assign(cluster='k',combined=True,joint=True)
 a=compare(z,z);assert a['mae']['mean']==0.0 and a['paired_MAE_minus_zero']['mean']==-1.5
 assert compare_arms(z,z)['mean']==0.
 old=nulls(z,z[['background','sumhat']])
 assert old.equals(nulls(z,z.assign(i_true=5000)[['background','sumhat']]))
 print('S1 synthetic scoring and calibration tests passed')
