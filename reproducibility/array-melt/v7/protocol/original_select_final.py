"""Rank exactly 30 eligible dev results. Eligibility is subject to independent audit."""
import hashlib
import json
from pathlib import Path
import sys
from evaluate import evaluate, ROOT


def rank_key(row):
    return row['mae'], row['rmse'], row['index']


def select(base):
    count = json.loads((ROOT / 'contract.json').read_text())['candidate_count']
    results = []
    for i in range(1, count + 1):
        path = Path(base) / f'{i:02d}' / 'dev.csv'
        results.append(dict(index=i, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                            **evaluate('dev', path)))
    return dict(selected=min(results, key=rank_key)['index'], candidates=results)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('python feedback/select_final.py CANDIDATES')
    print(json.dumps(select(sys.argv[1]), indent=2, allow_nan=False))
