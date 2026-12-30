"""Input-only inference on an existing measurement file. This module never opens a cohort or a label file."""
import argparse,json,math
from pathlib import Path
from states import load_inputs,Cohort,save_predictions,sha
from solve import predict
ROOT=Path(__file__).resolve().parent
def reference(c,name,file):
    if name in ('K88','V88','V75'):return c.E[name]
    f=json.loads(file.read_text())
    if name.endswith('_ref'):return c.E[name[:-4]]+f['shifts'][name[:-4]]
    if name not in ('Compact88','Rich88'):raise ValueError(name)
    coeff={tuple(k):v for k,v in f[name]}
    pred=[]
    for k,h in zip(c.E['K88'],c.rows):
        row=h.rich if name=='Rich88' else h.compact
        pred.append(k+math.fsum(coeff.get(a,0.)*b for a,b in row.items()))
    return pred
def apply(c,name,folder):
    if name in ('V88','V75','K88','V88_ref','V75_ref','K88_ref','Compact88','Rich88'):
        return reference(c,name,folder/'fixed.json')
    params=json.loads((folder/(name+'.json')).read_text())
    if params['name']!=name:raise ValueError('model identity')
    return predict(c,params)[0]
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path,help='input only, id,sequence,structure')
    parser.add_argument('output',type=Path,help='new prediction CSV, or new directory with --model all')
    parser.add_argument('--model',default='overall')
    parser.add_argument('--bundle',type=Path,default=ROOT/'frozen')
    args=parser.parse_args()
    folder=args.bundle
    metadata=json.loads((folder/'selection.json').read_text())
    for filename,digest in metadata['files'].items():
        if sha(folder/filename)!=digest:raise ValueError(filename)
    names=metadata['models']
    which=metadata.get(args.model,args.model) if args.model in ('overall','mechanism') else args.model
    if which!='all' and which not in names:raise ValueError('Choose overall, mechanism, all or one named frozen model')
    c=Cohort(load_inputs(args.input))
    if which=='all':
        args.output.mkdir(exist_ok=False,parents=True)
        for n in names:save_predictions(args.output/(n+'.csv'),c.obs,apply(c,n,folder))
    else:save_predictions(args.output,c.obs,apply(c,which,folder))
if __name__=='__main__':main()
