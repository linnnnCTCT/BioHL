#!/usr/bin/env bash
# Run from a fresh clone of this evaluation branch, in a path without spaces.
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export PYTHON=python PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export MPLBACKEND=Agg MPLCONFIGDIR="$PWD/work/matplotlib"
python -c 'assert __debug__, "Do not use python -O"'
python prepare.py
python test_paired.py
echo "Reconstructing development histories. Logs under work/"
(cd work/A && python prepare.py && python verify.py && python verify.py --replay all) >work/a.log 2>&1 &
a=$!
(cd work/B && python prepare.py && python checks.py && python submission.py && bash replay-all.sh) >work/b.log 2>&1 &
b=$!
(cd work/S && ./reproduce.sh --development) >work/s-fit.log 2>&1 &
s=$!
wait "$s"
python outside.py
wait "$a"
wait "$b"
python ledger.py
echo "Rebuilding frozen predictions"
python comparators.py P >work/p.log 2>&1 &
p=$!
python comparators.py F >work/f.log 2>&1 &
f=$!
python predict.py A
python predict.py B
python predict.py S
python predict.py external
python historical.py
wait "$p"
wait "$f"
python pin.py
echo "Prediction digests agree. Opening the locked readouts."
(cd work/S && ./reproduce.sh --test) >work/stage-readout.log 2>&1 &
s=$!
python readout.py
wait "$s"
python check.py
echo "Verified. Fresh aggregate tables are under work/report/."
