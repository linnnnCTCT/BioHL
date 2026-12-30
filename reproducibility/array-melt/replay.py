#!/usr/bin/env python3
"""Replay the selected original frozen programs with public source identifiers."""
import argparse, subprocess,sys,os,json,hashlib
from pathlib import Path
import pandas as pd
from evaluate import load,compare
ROOT=Path(__file__).resolve().parent
V7={'A_prior':'A/control/submission','A_final':'A/finalist/submission','B_prior':'B/reference/00/submission','B_final':'B/finalist/submission'}
AM={'AM41':'41','AM46':'46','Rich88':'Rich88'}
def replay(data,out,part):
 out.mkdir(parents=True,exist_ok=True);data=data.resolve();out=out.resolve()
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',BLIS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
 labels=load(data/f'{part}_labels.csv')
 commands={}
 metrics={}
 for name,model in V7.items():
  commands[name]=[sys.executable,'-B',str(ROOT/'v7/protocol/runner.py'),str(ROOT/'v7'/model),str(data/f'{part}.csv'),str(out/(name+'.csv'))]
 for name,model in AM.items():
  commands[name]=[sys.executable,'-B',str(ROOT/'am-mech/inference.py'),str(data/f'{part}.csv'),str(out/(name+'.csv')),'--model',model]
 for name,cmd in commands.items():
  subprocess.run(cmd,env=env,check=True)
  value=load(out/(name+'.csv'))
  metrics[name]=compare(labels,value)
  metrics[name]['sha256']=hashlib.sha256((out/(name+'.csv')).read_bytes()).hexdigest()
  print(name,metrics[name],flush=True)
 (out/'metrics.json').write_text(json.dumps(metrics,indent=2)+'\n')
 wide=pd.DataFrame(index=labels.index)
 for k in metrics:wide[k]=load(out/(k+'.csv')).loc[labels.index,'dg37']
 wide.to_csv(out/'predictions.csv',lineterminator='\n')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--partition',choices=['fit','dev','test'],default='test');a=p.parse_args();replay(a.data,a.output,a.partition)
