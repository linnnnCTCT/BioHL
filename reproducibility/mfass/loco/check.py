"""Validate archived sources, commitments, inputs and score release. No refit."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

from download import ROOT, digest, require
from rebuild import CO, MANIFEST, CHROMS, public_id
from score import comparisons, write, read_scores

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def verify_archive():
    p=ROOT/'provenance/original-receipts.json'
    rec=json.loads(p.read_text())
    require(rec['R1']['status']=='HOLD' and rec['R1']['evaluation']=='not_run','Prior audit decision')
    require(rec['H_score_lock_utc']<rec['LOCO_labels_start_utc']<rec['LOCO_score_lock_utc'],'Historical order')
    require(digest(ROOT/'archive/metrics.py')==rec['original_metrics_sha256'],'Historical scorer')
    archive=ROOT/'archive'
    require(digest(archive/'MFASS-LOCO-R1-protocol.md')=='bcc111858117317ba276d03d9f36db0f0064f9c4c88b607a01c242a7f3ff6438','R1 protocol')
    require(digest(archive/'MFASS-R1-REF.csv')=='a1f011a44043b3e3b693b9ec93ab24733657caa56fdc28e2fdad0a92381763db','R1-REF table')
    dev=archive/'MFASS-R1-REF-DEV.csv'
    require(digest(dev)=='d38b0fe418f1813beaefe94a055a346ce0ff1c1e60fad6f2c3ad597d1866ee76','DEV release')
    logs=read(dev)
    require(len(logs)==60,'DEV coverage')
    for t,name in [('A','A26'),('B','B30')]:
        z=rec['recovered_inputs'][name]
        model=ROOT/'models'/name
        for historical,checksum in z['retained_original_files'].items():
            require(digest(model/Path(historical).name)==checksum,'Original entry mismatch')
        lock=json.loads((model/'LOCK.json').read_text())
        require(z['author_package_sha256']==lock.get('zip_in_sha256',lock['input_sha256']),'Author package mismatch')
        require(digest(model/'entry.py')==lock['entry_sha256'] and lock['seed']==261100241,'Finalist or seed')
        manifest=json.loads((archive/(t+'-MANIFEST.json')).read_text())['files']
        for item in ['GUIDE.md','verify.py','TRACK.md']:
            require(digest(archive/(t+'-'+item if item=='TRACK.md' else item))==manifest[item]['sha256'],'Task document')
        for item,q in CO['author_hashes'].items():
            require(q==manifest[item]['sha256'],'Author NPZ digest')
        rows=read(model/('ledger.csv' if t=='A' else 'LEDGER.csv'))
        batches=json.loads((model/('registrations.json' if t=='A' else 'batch-commitments.json')).read_text())
        reference=[r for r in logs if r['组别']==t]
        require(len(rows)==len(reference)==30 and len(batches)==6,'Development lineage')
        for j,(row,original) in enumerate(zip(rows,reference,strict=True)):
            batch=j//5
            require(int(row['batch'])==batch+1==batches[batch]['batch'],'Batch order')
            require(int(row['candidate'].lstrip(t))==j+1 and original['候选']==t+f'{j+1:02d}','Candidate identity')
            code=row.get('source_sha256') or row['code_sha256']
            require(code==batches[batch]['source_sha256' if t=='A' else 'hashes'][j%5],'Candidate commitment')
            require(float(row.get('dev_ap') or row['pooled_dev_ap'])==float(original['合并AP']),'Candidate AP')
            if original['原冻结胜者']=='1':
                require(original['候选']==name and code==lock['entry_sha256'],'Frozen selection')
        require(sum(v['原冻结胜者']=='1' for v in reference)==1,'One locked program per group')
    print('Checked frozen sources, two author manifests, 12 batches and 60 ledger entries.')

def verify_predictions():
    rows=read(MANIFEST)
    ids=[r['record_id'] for r in rows]
    require(len(set(ids))==len(ids)==27733,'Expected unique records')
    sibling=ROOT.parent/'loco_membership.csv.gz'
    if sibling.is_file():
        upstream=gzip.decompress(sibling.read_bytes())
        require(hashlib.sha256(upstream).hexdigest()=='c5ff590aed7d2a3e9da465315de92c4d3de2bffcc7df2bd4d172a9cdb690f111','External manifest has changed')
        public={(public_id(k['source_line']),k['split'],k['chromosome']) for k in csv.DictReader(io.StringIO(upstream.decode('ascii')))}
        require(public=={(q['record_id'],q['partition'],q['loco_fold']) for q in rows},'Sibling public manifest')
        print('All row IDs, folds and partitions agree with the independent public-source manifest.')
    for name in CHROMS:
        require(sum(r['loco_fold']==name for r in rows)==CO['chr_n'][name],'LOCO sizes')
    for r in rows:
        require(r['loco_fold'] in CO['split'][r['partition']],'Membership')
    out=ROOT/'results'
    held=[r['record_id'] for r in rows if r['partition']=='H']
    require(len(held)==7345 and digest(out/'H-replay.csv')==(out/'H.lock').read_text().strip(),'H lock')
    for scope,expected in [('H',held),('LOCO',ids)]:
        pred=out/(scope+'-replay.csv')
        read_scores(pred,dict.fromkeys(expected))
    print('Checked public IDs, coverage and finite scores for H and LOCO.')

def verify_recomputed(cache):
    result=comparisons(cache,ROOT/'results')
    buf=io.StringIO()
    write(result,buf)
    expected=list(csv.reader((ROOT/'results/comparison.csv').read_text().splitlines()))
    current=list(csv.reader(buf.getvalue().splitlines()))
    require(len(current)==len(expected)==113 and current[0]==expected[0],'Comparison table')
    for a,b in zip(current[1:],expected[1:],strict=True):
        require(a[:4]==b[:4],'Metric identity')
        require(all(abs(float(x)-float(y))<=2e-13 for x,y in zip(a[4:],b[4:],strict=True)),'Metric recalculation')
    print('All 112 aggregate comparisons reproduced from published v2 labels and replay scores.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path)
    parser.add_argument('--archive-only',action='store_true')
    args=parser.parse_args()
    verify_archive()
    if not args.archive_only:
        verify_predictions()
        if args.cache:
            verify_recomputed(args.cache)
