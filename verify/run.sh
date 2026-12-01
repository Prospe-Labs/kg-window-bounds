#!/bin/sh
# Reproduces the bound.  Usage: ./run.sh [L] [m'] [N]     (defaults: L = 1201, m' = 601, N = 32768)
# About 25 minutes on one core for the defaults.  Needs python3 and numpy only.
set -e
L="${1:-1201}"; MP="${2:-601}"; N="${3:-32768}"
python3 smooth.py ../model/J8b.json "$L" "$N" "c-$L.csv"
python3 kernel.py "$MP" "mu-$MP.json"
python3 bound.py "c-$L.csv" "mu-$MP.json" "bound-$MP.json"
if [ "$L" = 1201 ]; then python3 cross_check.py "c-$L.csv" ../results/second-enclosure.json "mu-$MP.json"; fi
