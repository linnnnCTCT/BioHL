"""Reaggregate SPURS Fig. 2b,c source values, never expose TEST names."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from article_source import fetch_table,base
def main():
    t=fetch_table()
    a=[r[0] for r in t[1:]]
    b=set(n.split('.pdb')[0].replace('|',':') for n in pd.read_csv('source/mega_test.csv',usecols=['WT_name']).WT_name)
    assert len(a)==len(set(a))==28 and set(a)==b
    vals=np.array([r[1:] for r in t[1:]])
    assert vals.shape==(28,6) and np.isfinite(vals).all()
    out={'source':base,'worksheet':'fig2b,c','n_matching_wt':28,'level':'published per-protein Spearman, not predictions',
         'sheet_xml_sha256':hashlib.sha256(Path('source/spread_xl_worksheets_sheet2.xml').read_bytes()).hexdigest(),
         'models':{k:{'median':float(round(np.median(v),8)),'mean':float(round(np.mean(v),8))}
                   for k,v in zip(t[0],vals.T)}}
    print(json.dumps(out,indent=2))
    Path('reports/spurs_source.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
