#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
jobs=${JOBS:-4}
flags=()
case ${1:-primary} in
    primary) ;;
    audit) flags+=(-DAUDIT) ;;
    *) echo 'Usage: bash reproduce.sh [primary|audit]' >&2; exit 2 ;;
esac
"${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra "${flags[@]}" surface.cpp -o "$work/search"
export work
seq 0 63 | xargs -n 1 -P "$jobs" sh -ec '"$work/search" 144 "$0" 64 > "$work/log.$0"'
python3 check.py "$work"/log.*
