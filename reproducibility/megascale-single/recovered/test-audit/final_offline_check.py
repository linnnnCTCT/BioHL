"""Offline integrity, aggregation and paired-difference checks. No dataset or inference access."""
from pathlib import Path
import csv,hashlib,json,math,re
root=Path(__file__).resolve().parent
prefix='MS1_v1_TEST_'
def require(ok):
    if not ok:raise ValueError('Aggregate audit check failed')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(n):return json.loads((root/n).read_text(encoding='utf-8'))
def rows(n):
    with (root/(prefix+n+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def same(v,k):
    if k is None:return not v
    return math.isclose(float(v),float(k),rel_tol=1e-13,abs_tol=1e-14)
def main():
    seen=set()
    for line in (root/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        expected,n=line.split('  ',1)
        require(re.fullmatch(r'[a-zA-Z0-9_./-]+',n) and (root/n).resolve().is_relative_to(root))
        require(n not in seen and digest(root/n)==expected);seen.add(n)
    require('final_offline_check.py' in seen)
    m=read(prefix+'recompute_manifest.json');log=read(prefix+'audit_log.json')
    for n,h in m['internal_log_sha256'].items():require(digest(root/'records'/n)==h)
    scores=read('records/scores.json')['scores']
    original=read('records/uncertainty.json')['summary']
    data=rows('aggregate')
    require(len(data)==len(scores)==log['score_calls']==13)
    require(set(scores)=={v['model'] for v in data}==set(m['models']))
    for t in data:
        k=t['model'];s=scores[k]
        require(int(t['n'])==s['n']==28172 and int(t['proteins'])==28 and int(t['clusters'])==21)
        require(same(t['primary'],s['protein_median']['spearman']))
        require(log['prediction_audit'][k]['sha256']==m['official_csv_sha256'][k])
        for bucket in ('pooled','protein_mean','protein_median'):
            for stat,val in s[bucket].items():require(same(t[bucket+'_'+stat],val))
    def point(k,metric):
        if metric=='median_protein_spearman':return scores[k]['primary']
        if metric=='mean_protein_spearman':return scores[k]['protein_mean']['spearman']
        return scores[k]['pooled'][metric.removeprefix('pooled_')]
    count=0
    for name,expected in [('intervals',118),('paired',180)]:
        data=rows(name)
        require(len(data)==expected)
        keys=set()
        for t in data:
            key=t['metric'];u=original[t['resampling_unit']]
            require(int(t['units'])==u['n_units'] and int(t['seed'])==31017 and int(t['replicates'])==10000)
            if name=='paired':
                a,b=t['first'],t['second']
                r=next(v for v in u['paired'] if (v['a'],v['b'])==(a,b))['metrics'][key]
                require(same(t['first_minus_second'],point(a,key)-point(b,key)))
                ident=(t['resampling_unit'],a,b,key)
            else:
                r=u['models'][t['model']][key]
                require(same(t['point'],point(t['model'],key)))
                ident=(t['resampling_unit'],t['model'],key)
            require(ident not in keys);keys.add(ident)
            require(same(t['ci95_low'],r['low']) and same(t['ci95_high'],r['high']) and r['low']<=r['high'])
            count+=1
    require(len(rows('literature'))==7)
    print(f'OK | {len(seen)} verified files | 13 fixed evaluations | {count} interval records')
if __name__=='__main__':main()
