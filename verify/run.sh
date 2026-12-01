#!/bin/sh
# Reproduces the bound.  Usage: ./run.sh [L] [m'] [N]     (defaults: L = 801, m' = 401, N = 32768)
# About 10 minutes on one core for the defaults.  Needs python3 and numpy only.
set -e
L="${1:-801}"; MP="${2:-401}"; N="${3:-32768}"
python3 smooth.py ../model/J8a.json "$L" "$N" "c-$L.csv"
python3 kernel.py "$MP" "mu-$MP.json"
python3 bound.py "c-$L.csv" "mu-$MP.json" "bound-$MP.json"
[ "$L" = 801 ] && python3 cross_check.py "c-$L.csv" ../results/second-enclosure.json "mu-$MP.json"
