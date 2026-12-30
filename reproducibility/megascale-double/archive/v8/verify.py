"""Verify only published aggregate counts, SHA-256 commitments and summary arithmetic."""
import csv
import hashlib
import math
from pathlib import Path

root = Path(__file__).resolve().parent
def check(condition, label):
    if not condition:
        raise ValueError(label)
def close(left, right):
    return math.isclose(float(left), float(right), abs_tol=2e-8, rel_tol=1e-8)
def rows(table):
    with (root / 'tables' / (table + '.csv')).open(encoding='utf-8', newline='') as stream:
        values = list(csv.DictReader(stream))
    check(values and all(None not in r for r in values), table)
    return values
def count(data, column):
    return sum(int(r[column]) for r in data)

manifest = (root / 'SHA256SUMS').read_text(encoding='utf-8').splitlines()
for entry in manifest:
    digest, name = entry.split('  ', 1)
    item = root / name
    check(root in item.resolve().parents and item.is_file(), name)
    check(hashlib.sha256(item.read_bytes()).hexdigest() == digest, name)
single = rows('published_split_counts')
check(count(single,'source_nominal_with_wt') == 272712, 'source entries')
check(count(single,'hf_single_fixed') == 271231, 'fixed single substitutions')
for row in single:
    check(int(row['source_nominal_with_wt']) == int(row['source_wt_rows']) + int(row['hf_single_fixed']), 'WT accounting')
double = rows('double_counts')
check(count(double,'also_two_singles') == 127476 and count(double,'paired_refs') == 153, 'double denominator')
dt = next(r for r in double if r['role']=='test')
check(int(dt['first_check'])-int(dt['both_check']) == 1097, 'double check')
part = [r for r in rows('fixed_overlap') if r['v6']=='test']
fold = [r for r in rows('fold_overlap') if r['v6']=='test' and r['partition']=='test']
for panel in [part,fold]:
    for k,n in {'backgrounds':28, 'new_vs_fit_dev_refs':0, 'sites':78, 'blocks':56,
                'singles':1225, 'constituent_singles':1201, 'all_four_verified':11454,
                'doubles':11454, 'constituents_exposed':0, 'sites_exposed':0,
                'double_exposed':0, 'single_exposed':0}.items():
        check(count(panel,k)==n, k)
test = next(r for r in part if r['partition']=='test')
check([int(test[k]) for k in ('backgrounds','singles','constituent_singles','doubles')]==[1,57,56,1006], 'fixed overlap')
sc = {(r['labels'],r['endpoint'],r['method']):r for r in rows('frozen_rescore')}
check(len(sc)==24, 'coverage')
for row in rows('paired_v6'):
    aa,bb = row['contrast'].split('-')
    key = row['labels'],row['endpoint']
    med = 'background_median_rho'
    check(close(float(sc[key+(aa,)][med])-float(sc[key+(bb,)][med]),row['delta_medians']), 'paired medians')
for row in rows('additive'):
    for key,delta in [('mean_ref_rho','mean_ref_delta'),('pooled_rho','pooled_rho_delta'),('pooled_mae','pooled_mae_delta')]:
        check(close(float(row[key+'_full'])-float(row[key+'_sum']), row[delta]), 'additive check')
    model = sc[(row['label'],'D2',row['method'])]
    check(close(model['pooled_spearman'],row['pooled_rho_full']), 'D2 rho')
    check(close(model['pooled_mae'],row['pooled_mae_full']), 'D2 MAE')
for row in rows('original_I'):
    if row['metric'] in ('rho','mae') and row['method'] in ('A0','A1','B0','B1'):
        v6 = sc[('s1','I',row['method'])]
        check(close(row['mean'], v6['block_hierarchical_'+row['metric']]), 'original I')
for row in rows('literature'):
    check(row['comparison_to_v6']=='unmatched', 'external match')
s = {r['model']:r for r in rows('spurs_source_summary')}
check(close(float(s['SPURS']['median'])-float(s['ThermoMPNN']['median']),rows('spurs_paired')[0]['median_difference']), 'source summary')
print('PASS - published file hashes, counts, original I, paired and additive summary arithmetic')
