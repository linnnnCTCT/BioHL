"""Read aggregate records only. Run in the private audit folder using python -B verify.py."""
from pathlib import Path
import hashlib, json, sys, csv, io
assert __debug__
root=Path(__file__).resolve().parent
def sha(b):return hashlib.sha256(b).hexdigest()
items={}
for line in (root/'SHA256SUMS').read_text().splitlines():
    h,n=line.split('  ')
    assert Path(n).name==n and n not in items and not (root/n).is_symlink()
    items[n]=(root/n).read_bytes()
    assert sha(items[n])==h,n
assert set(x.name for x in root.iterdir() if x.is_file())==set(items)|{'SHA256SUMS'}
def get(n):return json.loads(items[n])
pre=get('preflight.json')
assert pre['study']=='V33' and not pre['TEST_opened_in_preflight']
assert sha(items['score.py'])==pre['files_sha256']['score.py']=='133bdf95fa6e0d22d966978b69b89a49d6a04279603272c5cafc49955d30847d'
for name in ['PROTOCOL.zh.md','PLAN.zh.md','OPERATIONS.zh.md']:
    assert sha(items[name])==pre['files_sha256'][name]
assert pre['cohort']['splits']['TEST']['N']==9275 and pre['cohort']['splits']['TEST']['positive']==381
for arm,entry in pre['selection_by_role'].items():
    d=entry['all_30_archives_and_DEV']
    assert entry['n']==len(d)==30 and set(d)=={arm+f'{i:02d}' for i in range(1,31)}
    winners=[i for i in d if d[i]['AP']==max(v['AP'] for v in d.values())]
    assert winners==[entry['unique_max']]
    x=winners[0]
    assert d[x]['archive_sha256']==pre['archives'][x]['archive_sha256']
    assert d[x]['AP']==entry['AP']==pre['archives'][x]['DEV_AP']==pre['archived_DEV'][x]['aggregate']['AP']
    print('DEV',arm,len(d),x,d[x]['AP'])
assert pre['archives']['A29']['members']['prior.py']==pre['archives']['P00']['members']['predict.py']
for n,h in pre['A29_parameters']['byte_match'].items():assert h==pre['archives']['A29']['members'][n]
assert pre['A29_parameters']['diagnostic_OOF_npy_byte_match']==False
for m,x in pre['archived_DEV'].items():
    assert x['two_runs_identical'] and x['valid_unique_finite'] and x['n']==9664 and abs(x['aggregate']['AP']-x['independent_AP'])<1e-12
sup=pre['DEV_support']
assert sum(z['n'] for z in sup['groups'].values())==9664
assert sum(z['positive'] for z in sup['groups'].values())==358
assert sup['within_background']['pairs']==4992 and sup['within_background']['mixed_backgrounds']==192
x,y=[pre['archived_DEV'][k]['aggregate'] for k in ['C26','C24']]
assert x['within_background']==y['within_background'] and x['within_background']['pair_count']==4992
d=pre['C26_minus_C24_DEV']
assert not d['criteria']['local_joint'] and x['AP']-y['AP']==d['comparisons']['AP']>0
assert x['group_AP']['upstr_intron']-y['group_AP']['upstr_intron']==d['comparisons']['target_AP']<0
csvfile=next(n for n in items if n.endswith('.metrics.csv'))
rows=list(csv.DictReader(io.StringIO(items[csvfile].decode('utf-8-sig'))))
assert len({(v['阶段'],v['范围'],v['对象']) for v in rows})==len(rows)
for z in rows:
    assert 0<=float(z['数值'])<=1
    assert float(z['阳性比例'])==int(z['阳性数'])/int(z['记录数'])
    if z['阶段']=='重复开发':assert float(z['数值'])==pre['archived_DEV'][z['对象']]['aggregate']['AP']
t=[v for v in rows if v['阶段']=='正式终评']
if 'verified-final.json' in items:
    r=get('verified-final.json')
    for routine,h in [('final-consumed.json','consumed_sha256'),('final-aggregate.json','aggregate_sha256'),('final-selection.json','selection_sha256')]:assert sha(items[routine])==r[h]
    sel=get('final-selection.json'); a=get('final-aggregate.json'); u=get('final-consumed.json')
    assert u['selection']==sel and sel['approved_for_one_final']
    assert sel['scorer_sha256']==sha(items['score.py']) and sel['bundle_sha256']==pre['archives'][r['candidate']]['archive_sha256']
    assert r['verified'] and len(t)==1 and a['split']=='TEST' and a['N']==9275
    assert a['paired_AP_difference']==a['AP']-a['reference_AP']==float(t[0]['差值'])
    assert a['AP']==float(t[0]['数值']) and abs(a['reference_AP']-.471729147066)<1e-11
    b=a['cluster_bootstrap']
    assert b['resamples']==10000 and b['groups']==526 and b['percentiles_2_5_97_5']==[float(t[0]['区间下端_2.5%']),float(t[0]['区间上端_97.5%'])]
    assert r['formal_candidates']==['A29'] and r['formal_scoring_invocations']==1 and not r['author_disclosure']
    assert r['n_positive']==381 and r['n']==r['unique_finite_scores']==r['reference_scores_available']==9275
    assert r['n_groups']==526 and r['prevalence']==381/9275 and r['maximum_absolute_error']<1e-12
    assert sha(items['approved-final.json'])==sel['approval_record_sha256'] and sha(items['preflight.json'])==sel['prereview_sha256']
    assert get('approved-final.json')['only_approved_candidate']==r['candidate']==sel['candidate']=='A29'
    assert sha(items['formal-score-receipt.json'])==r['final_score_receipt_sha256']
    receipt=get('formal-score-receipt.json')
    assert all(receipt[k]==v for k,v in get('formal-score-start.json').items())
    assert receipt['exit_code']==0 and receipt['invocations_authorized']==1 and receipt['stderr_bytes']==0
    assert receipt['stdout_sha256']==sha((json.dumps(a,sort_keys=True,ensure_ascii=False,allow_nan=False)+'\n').encode())
    assert sha(items['frozen-runs.json'])==receipt['unlabeled_runs_sha256']==r['unlabeled_runs_sha256']
    runs=get('frozen-runs.json')
    assert len(runs['runs'])==2 and runs['byte_identical'] and not runs['truth_in_inference']
    assert all(g['sha256']==u['scores_sha256']==r['scores_sha256'] and g['unique_ids']==9275 and g['complete_finite'] and g['exit_code']==0 for g in runs['runs'])
    assert all(abs(x-a[name])==r['absolute_error'][name] for name,x in r['exact_rational_AP_independent'].items())
    assert r['maximum_absolute_error']==max(r['absolute_error'].values())
    assert all(runs['asset_sha256'][i]==pre['archives']['A29']['members'][i] for i in pre['A29_parameters']['execution_assets'])
    print('Formal score checked',r['candidate'],a['AP'])
else:
    assert not t and not any(name.startswith('final-') for name in items)
    print('Preflight only. No final HL result in this audit.')
print('Integrity and aggregate checks passed.')
