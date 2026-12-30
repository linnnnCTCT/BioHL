"""Verify the committed experiment and select by full-precision Spearman only."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
COUNT = 31
V3 = '80797ad6208e6d9f47f1616c4dbea09389e8c806aedee67c8f5abc6a694f3071'
PINNED = {
    'dev_sha256':'3d67bccaa472b012a4244f7f488f8b776bc91718c9bac2995d7f5faad440e8e8',
    'evaluator_sha256':'972dec2ad9384701b8d1c06d96ffacbbc679ec3270cbba9034593be109000c08',
    'ids_sha256':'4744da1a6b08670f9bcea7bf60187acd0c9e1d890362afc75a0f549ef0a7dedf',
    'python':'3.12.14', 'n':1849, 'symmetry_and_repeat':True
}


def git(*parts):
    return subprocess.check_output(['git', *parts],cwd=ROOT)


def snapshot(commit, path):
    return git('show', f'{commit}:{path}')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(ok, why):
    if not ok:
        raise RuntimeError(why)


def replay(code):
    with tempfile.TemporaryDirectory() as tmp:
        for name in ('score.py', 'test_score.py'):
            Path(tmp,name).write_bytes(snapshot(code,name))
        t = subprocess.run([sys.executable,'-B','-m','unittest','test_score'],
                           cwd=tmp, capture_output=True, text=True)
        require(t.returncode==0, t.stdout+t.stderr)


def audit(test=False):
    commits = git("log","--reverse","--format=%H%x09%cI%x09%P%x09%s","HEAD").decode().splitlines()
    require(len(commits)>=3*COUNT, 'full independent history required')
    rows, previous = [], ''
    for i in range(COUNT):
        n = f'{i:02}'
        base = f'rounds/{n}/'
        ids, times = {}, {}
        for j,stage in enumerate(('plan','code','result')):
            key,time,parents,title = commits[3*i+j].split('\t',3)
            require(parents==previous and title.startswith(f'{n} {stage} | '), title)
            previous = key
            ids[stage],times[stage] = key,time
        pl,co,res = (ids[t] for t in ('plan','code','result'))
        plan = snapshot(pl,base+'plan.md').decode()
        parent = None
        if i:
            parent = int(re.search(r'机制父轮 (\d+)',plan)[1])
            require(parent<i and rows[parent]['commits']['code'] in plan, n+' parent')
            require(git('diff','--name-only',pl+'~',pl).decode().strip()==base+'plan.md',n+' plan')
        files = git('ls-tree','--name-only','-r',co,base).decode().splitlines()
        require(base+'metrics.json' not in files and base+'decision.md' not in files,n+' ordering')
        tests = snapshot(co,base+'tests.txt').decode()
        require(tests.rstrip().endswith('OK'),n+' synthetic tests')
        count = int(re.search(r'Ran (\d+) tests',tests)[1])
        checksums = {s.split()[1]:s.split()[0] for s in
                     snapshot(co,base+'source.sha256').decode().splitlines()}
        for path in ('score.py','test_score.py'):
            require(sha(snapshot(co,path))==checksums[path],n+' code '+path)
        require(not git('diff','--name-only',co,res,'--','score.py','test_score.py'),n+' result')
        require(not git('diff','--name-only',res,'HEAD','--',base),n+' changed log')
        report = json.loads(snapshot(res,base+'metrics.json'))
        require(all(report[k]==v for k,v in PINNED.items()), n+' evaluation context')
        require(report['rule_sha256']==checksums['score.py'],n+' scored bytes')
        require(all(math.isfinite(report[k]) for k in ('spearman','pearson','rmse_raw')),n)
        require(report['same_gc']['pairs']==49566 and report['same_acgt_rc']['pairs']==206, n)
        require(snapshot(res,base+'decision.md').strip() and snapshot(res,base+'diagnostics.txt').strip(),n)
        if test:
            replay(co)
        rows.append(dict(round=i,parent=parent,mechanism=plan.splitlines()[0].split('· ')[-1],
                         commits=ids,utc=times,sha256=checksums,synthetic_tests=count,
                         failed_checks=[s for s in files if 'failed_tests_' in s],
                         spearman=report['spearman'],spearman_hex=report['spearman'].hex(),
                         pearson=report['pearson'],rmse_raw=report['rmse_raw'],
                         same_gc=report['same_gc']['concordance'],
                         same_acgt_rc=report['same_acgt_rc']['concordance']))
    require(rows[0]['sha256']['score.py']==V3, 'V3 mismatch')
    require(len({r['sha256']['score.py'] for r in rows})==COUNT, 'duplicate source')
    # Retaining the incumbent on an exact tie implements the earlier-round rule.
    best = rows[0]
    for row in rows[1:]:
        if row['spearman']>best['spearman']:
            best = row
    return dict(selected_round=best['round'], code_commit=best['commits']['code'],
                sha256=best['sha256'],spearman=best['spearman'],
                improvement=best['spearman']-rows[0]['spearman'],rounds=rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay-tests', action='store_true', help='replay every synthetic test suite')
    parser.add_argument('--check-frozen',action='store_true',help='compare final files to the winning snapshot')
    args=parser.parse_args()
    result=audit(args.replay_tests)
    if args.check_frozen:
        require(result==json.loads((ROOT/'selection.json').read_bytes()),'selection mismatch')
        for name, digest in result['sha256'].items():
            require(sha((ROOT/name).read_bytes())==digest and
                    (ROOT/name).read_bytes()==snapshot(result['code_commit'],name),name)
        result.pop('rounds')
    print(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))


if __name__=='__main__':
    main()
