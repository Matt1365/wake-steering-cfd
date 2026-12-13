#!/bin/bash
# Production cases on mesh h = D/8: single yawed turbine and the 7D pair.
# usage: scripts/run_sweep.sh single|pair [h] [ctp] [suffix]
set -e
cd "$(dirname "$0")/.."
H=${2:-0.125}; CTP=${3:-1.4224}; SUF=${4:-h8}
if [ "$1" = single ]; then
  for Y in 0 10 20 30; do
    python3 scripts/run_case.py --name single_yaw${Y}_${SUF} --h $H --length 0.07 --ctp $CTP --turbines "0,0,$Y" --outer 8 --first 500 --iters 150
  done
else
  for Y in ${YAWS:-0 10 20 25 30}; do
    python3 scripts/run_case.py --name pair_yaw${Y}_${SUF} --h $H --length 0.07 --ctp $CTP --turbines "0,0,$Y;7,0,0" --outer 10 --first 500 --iters 150
  done
fi
