"""Run one actuator-disk case with outer iterations on the disk thrust.

    python scripts/run_case.py --name single_h12 --h 0.0833333 --turbines "0,0,0"
    python scripts/run_case.py --name pair_yaw20 --h 0.0833333 --turbines "0,0,20;7,0,0"

Each outer step runs simpleFoam for --iters iterations with fixed disk forces, then updates every
thrust from the disk-averaged normal velocity (under-relaxed). Results: <case>/disk_history.json.
"""
import argparse
import json
import os
import re
import sys
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from wsc.case import n_cells, run, write_case, write_fvoptions_kernel  # noqa: E402
from wsc.disk import A_FULL, A_HALF, ct_prime, disk_velocity, induction, thrust  # noqa: E402
from wsc import abl  # noqa: E402
from wsc.field import grid  # noqa: E402

RUNS = os.environ.get("WSC_RUNS", os.path.join(ROOT, "runs"))
CT = 0.778                      # IEA 15 MW at 8 m/s (below rated)


def set_end(case, end):
    p = os.path.join(case, "system", "controlDict")
    s = open(p).read()
    s = re.sub(r"endTime\s+\d+;", f"endTime {end};", s)
    s = re.sub(r"writeInterval\s+\d+;", f"writeInterval {end};", s)
    open(p, "w").write(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--h", type=float, default=1 / 12)
    ap.add_argument("--turbines", default="0,0,0", help="x,y,yaw;x,y,yaw ...")
    ap.add_argument("--ctp", type=float, default=None, help="Ct' (default from Ct = 0.778)")
    ap.add_argument("--outer", type=int, default=10)
    ap.add_argument("--iters", type=int, default=150)
    ap.add_argument("--first", type=int, default=400)
    ap.add_argument("--relax", type=float, default=0.6)
    ap.add_argument("--length", type=float, default=0.25, help="ambient turbulence length scale / D")
    ap.add_argument("--ti", type=float, default=0.06)
    ap.add_argument("--abl", action="store_true", help="phase B2: log-law inflow over rough ground")
    ap.add_argument("--fixed-ct", type=float, default=None,
                    help="prescribe T = 1/2 Ct A U_inf^2 (single turbine, calibration of Ct')")
    a = ap.parse_args()
    turbines = [tuple(float(v) for v in t.split(",")) for t in a.turbines.split(";")]
    ctp = a.ctp or ct_prime(CT)
    case = os.path.join(RUNS, a.name)
    if a.abl:
        ustar, z0 = abl.write_abl_case(case, a.h, turbines, ti_hub=a.ti)
        run(case, "blockMesh", "log.mesh")
        abl.write_abl_fields(case, ustar, z0)
        area, zc = A_FULL, abl.Z_HUB
        # undisturbed rotor-averaged inflow speed (reference for Ct)
        zz = np.linspace(zc - 0.5, zc + 0.5, 2001)
        chord = 2 * np.sqrt(np.clip(0.25 - (zz - zc) ** 2, 0, None))
        u_ref = float(np.sum(abl.profiles(zz, ustar, z0)[0] * chord) / np.sum(chord))
    else:
        write_case(case, a.h, turbines, ti=a.ti, length=a.length)
        run(case, "blockMesh && topoSet", "log.mesh")
        area, zc, u_ref = A_HALF, 0.0, 1.0
    g = grid(case)
    ud0 = 1 - induction(CT)
    T = [thrust(ctp, u_ref * ud0 * (1 if i == 0 else 0.75), area) for i in range(len(turbines))]
    if a.fixed_ct is not None:
        T = [0.5 * a.fixed_ct * area * u_ref ** 2] * len(turbines)
    hist, end, t0 = [], 0, time.time()
    for step in range(a.outer):
        write_fvoptions_kernel(case, g, turbines, T, a.h, zc=zc)
        end += a.first if step == 0 else a.iters
        set_end(case, end)
        run(case, "simpleFoam", f"log.simpleFoam.{step}")
        ud = [disk_velocity(case, g, x0, y0, yaw, a.h, zc=zc) for (x0, y0, yaw) in turbines]
        T_new = [thrust(ctp, u, area) for u in ud] if a.fixed_ct is None else [0.5 * a.fixed_ct * area * u_ref ** 2] * len(ud)
        change = max(abs(tn - to) / max(to, 1e-12) for tn, to in zip(T_new, T))
        hist.append({"step": step, "iter": end, "ud": ud, "T": T, "T_new": T_new, "change": change,
                     "elapsed_s": time.time() - t0})
        print(f"step {step} iter {end} ud {[round(u, 4) for u in ud]} T {[round(t, 5) for t in T_new]} "
              f"change {change:.2e} {time.time() - t0:.0f}s", flush=True)
        T = [to + a.relax * (tn - to) for tn, to in zip(T_new, T)]
        if (change < 2e-3 and step >= 3) or (a.fixed_ct is not None and step >= 1):
            break
    # final consistent state: forces T were used for the last solution, ud measured on it
    out = {"name": a.name, "h": a.h, "cells": abl.n_cells(a.h) if a.abl else n_cells(a.h), "turbines": turbines, "ctp": ctp, "ct": CT,
           "ti": a.ti, "length": a.length, "ud": ud,
           "abl": a.abl, "u_ref": u_ref,
           "ct_inf": [hist[-1]["T"][i] / (0.5 * area * u_ref ** 2) for i in range(len(turbines))],
           "power_rel": [u ** 3 / ud[0] ** 3 for u in ud],
           "ctp_effective": [hist[-1]["T"][i] / (0.5 * area * u ** 2) for i, u in enumerate(ud)], "history": hist}
    json.dump(out, open(os.path.join(case, "disk_history.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "history"}))


if __name__ == "__main__":
    main()
