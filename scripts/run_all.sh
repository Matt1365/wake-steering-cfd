#!/bin/bash
# Full B1 run sequence (two queues, one core each). WSC_RUNS must be set.
cd "$(dirname "$0")/.."
q=$1
if [ "$q" = A ]; then
  for L in 0.07 0.25 0.10 0.05; do
    python3 scripts/run_case.py --name cal_h8_L${L/0./} --h 0.125 --length $L --fixed-ct 0.778 --outer 2 --first 600 --iters 200
  done
  CTP=$(python3 -c "import json;print(json.load(open('$WSC_RUNS/cal_h8_L07/disk_history.json'))['ctp_effective'][0])")
  echo "CTP h8 = $CTP"
  scripts/run_sweep.sh single 0.125 $CTP h8
  scripts/run_sweep.sh pair 0.125 $CTP h8
else
  python3 scripts/run_case.py --name ms_h12 --h 0.0833333 --length 0.07 --fixed-ct 0.778 --outer 2 --first 700 --iters 200
  CTP=$(python3 -c "import json;print(json.load(open('$WSC_RUNS/ms_h12/disk_history.json'))['ctp_effective'][0])")
  echo "CTP h12 = $CTP"
  YAWS="0 20" scripts/run_sweep.sh pair 0.0833333 $CTP h12
  python3 scripts/run_case.py --name ms_h16 --h 0.0625 --length 0.07 --fixed-ct 0.778 --outer 2 --first 900 --iters 200
fi
