"""Official aggregate results for all released HERMES seeds. No weights."""
from pathlib import Path
import hashlib,json
import pandas as pd
from urllib.request import urlopen
def main():
    names=set(n.split('.pdb')[0].replace('|',':').lower() for n in pd.read_csv('source/mega_test.csv',usecols=['WT_name']).WT_name)
    ref='998123e0b861f6af28dfbb58eb07d74d04066a1e'
    folder='trained_models/hermes_py_050_ft_mega_thermompnn_ddg_st/so3_convnet_noise=0.5_seed='
    base='https://raw.githubusercontent.com/StatPhysBio/hermes/'+ref+'/'+folder
    seeds=[];digests={}
    for seed in range(10000,10010):
        fn=Path('source',f'hermes_{seed}.tsv')
        path=base+str(seed)+'/test_results.txt'
        if not fn.exists():fn.write_bytes(urlopen(path,timeout=30).read(2000))
        digests[str(seed)]=hashlib.sha256(fn.read_bytes()).hexdigest()
        d=pd.read_csv(fn,sep='\t').set_index('pdbid')
        m=d.drop('overall')
        assert len(m)==len(names)==28 and set(m.index)==names
        seeds.append(dict(seed=seed,overall_pcc=d.loc['overall','pearsonr'],overall_rho=d.loc['overall','spearmanr'],
                          protein_median_rho=m.spearmanr.median(),protein_mean_rho=m.spearmanr.mean()))
    summary=pd.DataFrame(seeds).drop(columns='seed').agg(['mean','min','max']).round(8).to_dict()
    print(summary)
    o=dict(seed_source=base+'{seed}/test_results.txt',matching_wt=28,sha256=digests,seeds=seeds,summary=summary)
    out=Path('reports/hermes_source.json')
    if out.exists() and json.loads(out.read_text())['sha256']!=digests:raise ValueError('Unexpected source change')
    out.write_text(json.dumps(o,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
