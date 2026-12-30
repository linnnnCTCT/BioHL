#!/usr/bin/env bash
# Independent third-party reproduction only. Do not rerun the custodian's opening.
set -euo pipefail
umask 077
if [[ $# != 2 || ( $1 != --fresh && $1 != --verify-only ) || $2 != /* ]]; then
    echo 'Usage: bash reproduce.sh --fresh|--verify-only /absolute/private/path' >&2
    exit 2
fi
mode=$1
private=$(realpath -m -- "$2")
cd -- "$(dirname -- "$0")"
root=$(git rev-parse --show-toplevel)
if [[ $private == "$root" || $private == "$root/"* ]]; then
    echo 'Use an absolute private directory outside this repository.' >&2
    exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet --check SHA256SUMS
python3 -B -m unittest -v test_evaluate test_paired
if [[ $mode == --fresh ]]; then
    # Require a previously nonexistent directory. Never clear a private evaluation.
    mkdir -m 700 -- "$private"
    python3 -B prepare.py "$private" > "$private/receipt.json"
    cmp "$private/receipt.json" dev.lock.json
    python3 -B transport.py "$private" > "$private/external.json"
    cmp "$private/external.json" transport.lock.json
    python3 -B replay_dev.py "$private" --jobs 4
    cmp "$private/author-verified.json" author.lock.json
    python3 -B freeze_predictions.py "$private"
    cmp "$private/phase2/predictions.lock.json" predictions.lock.json
    python3 -B release_once.py "$private"
    cmp "$private/phase2/release.json" release.json
    python3 -B paired_results.py "$private"
    cmp "$private/phase2/primary.json" primary.json
    python3 -B exploratory.py "$private"
    cmp "$private/phase2/exploratory.json" exploratory.json
else
    test -f "$private/phase2/opened.json"
    test -f "$private/phase2/exploratory.json"
fi
python3 -B verify_results.py "$private"
