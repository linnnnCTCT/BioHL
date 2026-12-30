#!/usr/bin/env bash
set -euo pipefail
case "${1:---all}" in
  --development|--all)
    if [[ -e local/runs || -e local/release.started || -e local/freeze.json ]]; then
      echo "Use a fresh working directory for development." >&2
      exit 1
    fi
    ./run -m unittest -v
    ./run data.py
    ./run audit.py
    ./run suite.py fit
    ./run verify.py --dev
    ./run suite.py freeze
    [[ "${1:---all}" == --all ]] || exit 0
    ;;
  --test)
    [[ -f local/freeze.json && ! -e local/release.started ]] || {
      echo "An unused local freeze is required." >&2
      exit 1
    }
    ;;
  *) echo "usage: ./reproduce.sh [--development|--test|--all]" >&2; exit 2;;
esac
./run release.py
./run verify.py --local
