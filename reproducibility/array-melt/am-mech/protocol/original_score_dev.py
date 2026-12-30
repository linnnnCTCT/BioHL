"""Read a complete prediction CSV file or stdin. Optional per-record diagnostics."""
import argparse,csv,json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from records import ROOT,PARTS,verified,labels,read_prediction
verified(ROOT/'metrics.py','198e924303dbc1293fbbbf0b23f0fb8367f4b356afaeb7b1f626c37efe99ebce')
from metrics import score
def evaluate(split,b,diagnostics=None):
 y=labels(split);p=read_prediction(b,y)
 out=score(y.values(),(p[k] for k in y))
 if diagnostics is not None:
  with diagnostics.open('x',encoding='ascii',newline='') as stream:
   w=csv.writer(stream,lineterminator='\n')
   w.writerow(('id','observed_dg37','predicted_dg37','observed_minus_predicted','absolute_error'))
   for k,v in y.items():w.writerow((k,v,p[k],v-p[k],abs(v-p[k])))
 return out
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('csv',nargs='?',default='-')
 parser.add_argument('--split',choices=PARTS,default='dev')
 parser.add_argument('--diagnostics',type=Path)
 args=parser.parse_args()
 try:
  b=(sys.stdin.buffer.read() if args.csv=='-' else Path(args.csv).read_bytes())
  print(json.dumps(evaluate(args.split,b,args.diagnostics),separators=(',',':'),allow_nan=False))
 except (OSError,ValueError,OverflowError,csv.Error) as err:
  raise SystemExit('Rejected: '+str(err))
