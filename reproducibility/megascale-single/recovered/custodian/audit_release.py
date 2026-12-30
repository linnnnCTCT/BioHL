"""Positive schema and membership checks on the three actual delivery archives."""
import zipfile,hashlib,json
from pathlib import Path
import pandas as pd
def main():
    spec=json.loads(Path('reports/packages.json').read_text())
    seq='MS1_v1_sequences.zip'
    lab='MS1_v1_A_FIT_labels.zip'
    geo='MS1_v1_WT_auxiliary.zip'
    expected={seq:['AUTHOR.md','FIT.csv','DEV.csv','NOTICE.md'],lab:['FIT_labels.csv','NOTICE.md'],geo:['FIT_backbone.csv','DEV_backbone.csv','NOTICE.md']}
    for key,files in expected.items():
        p=Path('release')/key
        assert hashlib.sha256(p.read_bytes()).hexdigest()==spec[key]['sha256']
        with zipfile.ZipFile(p) as z:
            assert sorted(z.namelist())==sorted(files) and z.testzip() is None
    with zipfile.ZipFile(Path('release')/seq) as a,zipfile.ZipFile(Path('release')/lab) as b,zipfile.ZipFile(Path('release')/geo) as c:
        forbidden=set(pd.read_csv('private/TEST.csv',usecols=['id']).id)
        for split,n in [('FIT',215731),('DEV',27328)]:
            data=pd.read_csv(a.open(f'{split}.csv'),keep_default_na=False)
            assert list(data.columns)==['id','protein_id','cluster_id','wt_seq','mut_seq','pos','wt','mut']
            assert len(data)==data.id.nunique()==n and not set(data.id)&forbidden
            if split=='FIT':
                labels=pd.read_csv(b.open('FIT_labels.csv'),float_precision='round_trip')
                assert list(labels.columns)==['id','ddg'] and labels.id.equals(data.id)
            geom=pd.read_csv(c.open(f'{split}_backbone.csv'))
            assert list(geom)==['protein_id','pos']+[a+'_'+b for a in ['N','CA','C','O'] for b in 'xyz']
            assert set(geom.protein_id)==set(data.protein_id)
            assert not geom.duplicated(['protein_id','pos']).any()
            assert len(geom)==data.drop_duplicates('protein_id').wt_seq.str.len().sum()
            print(split,len(data),len(geom),'validated')
if __name__=='__main__':main()
