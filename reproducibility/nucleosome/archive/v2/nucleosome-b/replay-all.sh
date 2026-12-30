#!/usr/bin/env bash
# Run after prepare.py in the pinned Python environment.
set -euo pipefail
python freeze.py
{
    printf "ref\n"
    for i in $(seq -w 1 30); do
        printf '%sa\n%sb\n%sc\n' "$i" "$i" "$i"
    done
} | xargs -n1 -P3 python run.py replay
