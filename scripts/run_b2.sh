#!/bin/bash
# Phase B2 (ABL inflow) run sequence on two cores. WSC_RUNS must be set.
cd "$(dirname "$0")/.."
R=$WSC_RUNS
ctp() { python3 -c "import json;print(json.load(open('$R/$1/disk_history.json'))['ctp_effective'][0])"; }
if [ "$1" = A ]; then
  python3 scripts/run_case.py --abl --name abl_cal_h8 --h 0.125 --fixed-ct 0.778 --outer 2 --first 800 --iters 200
  C=$(ctp abl_cal_h8); echo "CTP abl h8 = $C"
  for Y in 0 10 20 25 30; do
    python3 scripts/run_case.py --abl --name abl_pair_yaw${Y}_h8 --h 0.125 --ctp $C --turbines "0,0,$Y;7,0,0" --outer 10 --first 600 --iters 150
  done
else
  python3 scripts/run_case.py --abl --name abl_empty_h8 --h 0.125 --fixed-ct 0.0 --outer 2 --first 1000 --iters 200
  while [ ! -f $R/abl_cal_h8/disk_history.json ]; do sleep 30; done
  C=$(ctp abl_cal_h8)
  for Y in 0 10 20 30; do
    python3 scripts/run_case.py --abl --name abl_single_yaw${Y}_h8 --h 0.125 --ctp $C --turbines "0,0,$Y" --outer 8 --first 600 --iters 150
  done
  python3 scripts/run_case.py --abl --name abl_cal_h12 --h 0.0833333 --fixed-ct 0.778 --outer 2 --first 900 --iters 200
  C12=$(ctp abl_cal_h12)
  for Y in 0 20; do
    python3 scripts/run_case.py --abl --name abl_pair_yaw${Y}_h12 --h 0.0833333 --ctp $C12 --turbines "0,0,$Y;7,0,0" --outer 10 --first 700 --iters 150
  done
fi
