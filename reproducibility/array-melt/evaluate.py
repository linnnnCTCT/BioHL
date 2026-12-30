#!/usr/bin/env python3
"""Score one frozen predictor on exactly the historical records, no postprocessing."""
import argparse,json
import numpy as np,pandas as pd
from scipy.stats import pearsonr,spearmanr
from pathlib import Path
def load(path):
 d=pd.read_csv(path,dtype={'id':str},float_precision='round_trip')
 if d.id.isna().any() or d.id.duplicated().any() or not np.isfinite(d.dg37).all():
  raise ValueError('invalid/doubled or nonfinite record in '+str(path))
 return d.set_index('id')
def compare(y,p):
 assert set(y.index)==set(p.index) and len(y)==len(p)>1,'prediction coverage'
 z=p.loc[y.index,'dg37'].to_numpy();a=y.dg37.to_numpy();e=z-a
 return dict(n=len(a),mae=float(np.mean(abs(e))),rmse=float(np.sqrt(np.mean(e**2))),pearson=float(pearsonr(a,z).statistic),spearman=float(spearmanr(a,z).statistic),r2=float(1.-np.sum(e*e)/np.sum((a-a.mean())**2)))
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('labels',type=Path);p.add_argument('predictions',type=Path,nargs='+');p.add_argument('--table',action='store_true',help='each input is a wide prediction table: id plus model columns');a=p.parse_args()
 y=load(a.labels)
 for x in a.predictions:
  if not a.table:
   print(json.dumps({'prediction':str(x),**compare(y,load(x))}));continue
  z=pd.read_csv(x,dtype={'id':str,'source_id':str},float_precision='round_trip')
  if 'source_id' in z.columns and 'id' not in z.columns: z=z.rename(columns={'source_id':'id'})
  if z.id.isna().any() or z.id.duplicated().any():raise ValueError('invalid IDs')
  z=z.set_index('id')
  for k in z:
   if not np.isfinite(z[k]).all():raise ValueError('nonfinite prediction')
   print(json.dumps({'prediction':k,**compare(y,z[[k]].rename(columns={k:'dg37'}))}))
