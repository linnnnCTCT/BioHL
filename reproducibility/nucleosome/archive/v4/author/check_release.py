"""Smoke-test isolated API and CLI entry points using synthetic strings only."""
import importlib.util
import math
from pathlib import Path
from random import Random
import subprocess
import sys
import tempfile


def run():
    rng = Random(713)
    source = Path(__file__).with_name('score.py').read_bytes()
    rc = str.maketrans('ACGT','TGCA')
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp,'score.py')
        path.write_bytes(source)
        spec = importlib.util.spec_from_file_location("rule",path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cli = [sys.executable,'-I','-S','-B',str(path)]
        for size in (147,150):
            cases = [a*size for a in 'ACGT'] + [
                ''.join(rng.choices('ACGT',k=size)) for _ in range(128)]
            cases += [(a*size)[:size] for a in ('AT','GC','GA','TC','GTAACC','ACGGTTA')]
            values = [mod.score(s) for s in cases]
            assert all(type(x) is float and math.isfinite(x) for x in values)
            assert min(values) < max(values)
            for s,x in reversed(list(zip(cases,values))):
                assert mod.score(s)==x==mod.score(s.translate(rc)[::-1])
            t = subprocess.run(cli+[cases[4]], cwd=tmp, capture_output=True,text=True,check=True)
            assert not t.stderr and float(t.stdout)==values[4]
            print(size,len(cases),'synthetic API cases, exact RC and reverse replay, CLI passed')
        for bad in (None,0,b'A'*147,['A']*150,'','A'*146,'A'*148,'A'*149,'A'*151,
                    'A'*146+'N','A'*149+'c','A'*149+'\n','U'*150):
            exc = ValueError if isinstance(bad,str) else TypeError
            try:
                mod.score(bad)
            except exc:
                continue
            raise AssertionError('invalid input accepted')
        for bad in ('A'*148,'A'*149+'N','a'*147):
            t = subprocess.run(cli+[bad],cwd=tmp,capture_output=True)
            assert t.returncode == 2 and not t.stdout and t.stderr
        print('13 invalid API and 3 invalid CLI cases passed')


if __name__ == '__main__':
    run()
