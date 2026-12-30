"""Validate the shippable reports and custodian code without including any individual inputs."""
import json,hashlib,csv,zipfile
from pathlib import Path
from prepare import archive
def main():
    files=['AUTHOR.md','NOTICE.md','PROTOCOL.md','requirements.txt','comparisons.csv',
           'acquire.py','article_source.py','article_summary.py','audit_release.py','auxiliary.py','controls.py','feedback.py',
           'hermes_summary.py','paired.py','prepare.py','scorer.py','verify_hf.py','verify_scores.py','release_audit.py']
    artifacts=['counts','hf_check','packages','sealed','sources','spurs_source','hermes_source','controls_DEV','auxiliary_DEV','verification','license','paired_DEV']
    files+=['reports/'+k+'.json' for k in artifacts]+['reports/handoff.tsv']
    archive_path=Path('release/MS1_v1_custodian.zip')
    payload={k:Path(k).read_bytes() for k in files}
    for k,b in payload.items():
        if k.endswith('.json'):json.loads(b)
    hashlist=''.join(hashlib.sha256(b).hexdigest()+'  '+k+'\n' for k,b in sorted(payload.items()))
    payload['SHA256SUMS.txt']=hashlist.encode()
    data=archive(archive_path,payload)
    assert Path('release/MS1_v1_PROTOCOL.md').read_bytes()==payload['PROTOCOL.md']
    assert Path('release/MS1_v1_comparisons.csv').read_bytes()==payload['comparisons.csv']
    rows=list(csv.DictReader(Path('release/MS1_v1_comparisons.csv').open()))
    assert len(rows)==12 and all(None not in row and None not in row.values() for row in rows)
    assert 'TEST.csv' not in data['members']
    print(archive_path,data['bytes'],data['sha256'],len(data['members']))
if __name__=='__main__':main()
