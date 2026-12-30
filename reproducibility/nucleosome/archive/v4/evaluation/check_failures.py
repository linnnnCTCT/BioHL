"""Reconstruct ONLY the four superseded synthetic assertions, never modify a scoring rule."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from prepare import git_file, require, start
from replay_dev import FAILURES, FROZEN, encode, history


def replay_failed(rows):
    report = {}
    for n, name in FAILURES.items():
        row = rows[n]
        commit = row["commits"]["code"]
        code = git_file(commit, "score.py")
        test = git_file(commit, "test_score.py").decode()
        # Only assertion contexts described in the archived logs can be recovered.
        if n == 3:
            test = test.replace('score(substitute(seq, "G", 73))\n        side = score(substitute(seq, "G", 75))',
                                'score(substitute(seq, "A", 73))\n        side = score(substitute(seq, "A", 75))')
        elif n == 10:
            test = test.replace('_compliance("C"+s+"T", 1, True', '_compliance("A"+s+"T", 1, True')
        else:
            test = (test.replace("test_contact_overcomes_water", name)
                    .replace("test_in_phase_water_curvature", name)
                    .replace("assertGreater(together, apart)", "assertLess(together, apart)"))
        original = git_file(FROZEN, row["failed_checks"][0]).decode()
        with TemporaryDirectory(dir=Path.cwd()) as tmp:
            Path(tmp, "score.py").write_bytes(code)
            Path(tmp, "test_score.py").write_text(test)
            out = subprocess.run([sys.executable, "-E", "-S", "-B", "-m", "unittest",
                                  "test_score.MechanicalPredictions."+name], cwd=tmp,
                                 capture_output=True, text=True)
            expected = re.findall(r"^AssertionError: .+$", original, re.M)
            require(out.returncode == 1 and len(expected) == 1 and expected[0] in out.stderr
                    and "FAILED (failures=1)" in out.stderr, f"assertion mismatch {n}")
            report[str(n)] = dict(test=name, matched_archived_assertion=True)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("private_dir", type=Path)
    start(p.parse_args().private_dir)
    print(json.dumps(replay_failed(history()["rounds"]), indent=2))
