"""Utilities for isolated replays. All record-level data stay under work/."""
from pathlib import Path
import csv
import hashlib
import json
import os
import resource
import sys
import time

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent
W = ROOT / "work"
R = W / "report"
R.mkdir(exist_ok=True, parents=True)
S, A, B = (W / k for k in "SAB")
XLSX = "d5f60af56b64019b792735c6b259b16152433402c7526b7a80c1f72daec90be2"
PINS = {
    "S": "29072141902464a2109daa930ab849e5d4ace10b",
    "A": "a54b782f9551064da109b5bafc0f10752b3f777e",
    "B": "173ad159661b4fb0a4ae8155f11518e0f4ecbd93",
    "H": "2345c2f918059ffe5b8061b82d7a87cb7aaca209",
}


def use(base):
    os.chdir(base)
    sys.path.insert(0, str(base))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    return json.loads(Path(p).read_text())


def dump(p, data):
    Path(p).write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def table(p, rows):
    with p.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def measure(fn, *args):
    t, c = time.perf_counter(), time.process_time()
    value = fn(*args)
    return value, dict(wall_s=time.perf_counter()-t, cpu_s=time.process_time()-c,
                       process_peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def cohort(split):
    path = S / f"local/{split}.tsv"
    assert sha(path) == read(S / "results/split.json")["partitions"][split]["sha256"]
    with path.open() as f:
        return [(s, int(c), int(b), ids) for s, c, b, ids in csv.reader(f, delimiter="\t")]


def visible(split):
    assert split in ("train", "dev")
    path = S / f"local/{split}.json"
    assert sha(path) == read(S / "results/freeze.json")["sha256"][f"local/{split}.json"]
    return [s for s, *_ in cohort(split)], np.array(read(path)["y"])


def dev(p, target, expected=None, tol=1e-8):
    assert p.shape == target.shape and np.isfinite(p).all() and np.ptp(p) > 0
    stats = dict(spearman=float(np.corrcoef(rankdata(p), rankdata(target))[0, 1]),
                 pearson=float(np.corrcoef(p, target)[0, 1]),
                 rmse=float(np.sqrt(np.mean((p-target)**2))))
    if expected is not None:
        for k,v in stats.items():
            field = "rho" if k == "spearman" and "rho" in expected else k
            assert abs(v-expected[field]) < tol, (k,v,expected[field])
    return stats


def save(model, values, split="test"):
    values = np.asarray(values, dtype="<f8")
    count = 37 if split == "external" else len(cohort("test"))
    assert values.shape == (count,) and np.isfinite(values).all() and np.ptp(values) > 0
    folder = W / "pred" / split
    folder.mkdir(exist_ok=True, parents=True)
    np.save(folder / f"{model}.npy", values)


def incompatible(fn, *args):
    try:
        fn(*args, ["ACGT" * 36 + "ACG"])
    except ValueError as exc:
        assert "150" in str(exc)
        return str(exc)
    raise RuntimeError("Unexpected 147 nt support, stop before readout")
