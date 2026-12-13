#!/bin/bash
# Sensitivity of wake steering to the ambient eddy viscosity (uniform inflow, l = 0.25 D: nu_t,inf equal to the ABL hub value)
cd "$(dirname "$0")/.."
C=$(python3 -c "import json;print(json.load(open('$WSC_RUNS/cal_h8_L25/disk_history.json'))['ctp_effective'][0])")
for Y in 0 20; do
  python3 scripts/run_case.py --name sens_L25_pair_yaw${Y}_h8 --h 0.125 --length 0.25 --ctp $C --turbines "0,0,$Y;7,0,0" --outer 10 --first 500 --iters 150
done
python3 scripts/run_case.py --name sens_L25_single_yaw20_h8 --h 0.125 --length 0.25 --ctp $C --turbines "0,0,20" --outer 8 --first 500 --iters 150
