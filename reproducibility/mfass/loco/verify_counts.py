"""Recheck the published v2 labels from the same-release counts for the cleaned table."""
from collections import Counter
import argparse
import csv
from pathlib import Path

from download import obtain,require

def verify(cache):
    # The four bins and their two replicate proportions follow the pinned author script.
    obtain(cache,'initial-snv_data_clean.R')
    weights=(0.070,0.075,0.029,0.032,0.032,0.033,0.227,0.252)
    with obtain(cache,'initial-snv_v2_all_alignments.csv').open() as f:
        src=csv.reader(f)
        require(next(src)==['id']+[b+'-R'+t for b in ('Hi','IntHi','IntLo','Lo') for t in ('1','2')],'Count columns')
        data={row[0].replace('>','').split()[0]:tuple(map(float,row[1:])) for row in src}
    require(len(data)==63640,'Wrong release of read counts')
    size=[sum(col)/1e6 for col in zip(*data.values(),strict=True)]
    def measured(k):
        if k not in data:
            return 'missing',None
        v=data[k]
        raw=(sum(v[0::2]),sum(v[1::2]))
        if min(raw)<10:
            return 'low',None
        norm=[n/d*w for n,d,w in zip(v,size,weights,strict=True)]
        val=[]
        for offset in (0,1):
            a,b,c,d=norm[offset::2]
            val.append((.8*b+.95*c+d)/(a+b+c+d))
        if abs(val[0]-val[1])>.2:
            return 'discordant',None
        return 'measured',(raw,val)
    errors=[]
    tallies=Counter()
    with obtain(cache,'snv_data_clean.txt').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['category']!='mutant':
                continue
            reference,ctrl=measured(row['ensembl_id']+'_000')
            require(reference=='measured' and sum(ctrl[1])/2>=.50,'Natural reference filter')
            outcome,result=measured(row['id'])
            if outcome!='measured':
                require(row['strong_lof']==row['v2_dpsi']=='NA','Excluded row with v2 status')
                tallies[outcome]+=1
                continue
            raw,values=result
            for j in (0,1):
                r='R'+str(j+1)
                require(float(row['v2_'+r+'_sum'])==raw[j],'Read total')
                require(abs(float(row['v2_index_'+r])-values[j])<1e-12,'Replicate measurement')
                require(abs(float(row['nat_v2_index_'+r])-ctrl[1][j])<1e-12,'Reference measurement')
            change=sum(x-z for x,z in zip(values,ctrl[1],strict=True))/2
            errors.append(abs(change-float(row['v2_dpsi'])))
            actual='TRUE' if change<=-.5 else 'FALSE'
            require(row['strong_lof']==actual,'Threshold conflict')
            tallies[actual]+=1
    require(tallies==dict(missing=134,low=751,discordant=354,TRUE=1050,FALSE=26683),'Incomplete replicate audit')
    require(max(errors)<1e-12,'Mismatch with published effect')
    print('Replicates verified',dict(tallies),'maximum absolute change discrepancy',max(errors))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    verify(p.parse_args().cache)
