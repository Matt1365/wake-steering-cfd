"""Engineering-model reference (FLORIS, Gauss-curl hybrid) for the IEA 15 MW turbine.

Uniform inflow without shear or veer, so that it matches the CFD set-up exactly:
U = 8 m/s, TI = 6 %, hub height 150 m, D = 242.24 m.

Writes results/floris/{single_profiles.csv, single_centreline.csv, deflection.csv, pair_power.csv}.
"""
import json
import os

import numpy as np
import pandas as pd
from floris import FlorisModel

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT, "results", "floris")
U, TI, HUB, D = 8.0, 0.06, 150.0, 242.24
STATIONS = [2, 3, 4, 5, 6, 7, 8, 10, 12]
YAWS = [0, 10, 20, 30]
SPACING = 7.0


def model(layout_x, layout_y=None, shear=0.0):
    import floris
    import yaml
    cfg = yaml.safe_load(open(os.path.join(os.path.dirname(floris.__file__), "default_inputs.yaml")))
    turbine = yaml.safe_load(open(os.path.join(os.path.dirname(floris.__file__), "turbine_library", "iea_15MW.yaml")))
    cfg["farm"]["turbine_type"] = [turbine]
    fm = FlorisModel(cfg)
    n = len(layout_x)
    fm.set(layout_x=list(layout_x), layout_y=list(layout_y or [0.0] * n), turbine_type=[turbine] * n,
           wind_directions=[270.0], wind_speeds=[U], turbulence_intensities=[TI], wind_shear=shear,
           reference_wind_height=HUB)
    return fm


def plane(fm, yaw):
    fm.set(yaw_angles=np.array([[float(yaw)] + [0.0] * (fm.n_turbines - 1)], dtype=float))
    cp = fm.calculate_horizontal_plane(height=HUB, x_resolution=361, y_resolution=241,
                                       x_bounds=(-2 * D, 13 * D), y_bounds=(-2.5 * D, 2.5 * D))
    df = cp.df
    xs, ys = np.unique(df.x1), np.unique(df.x2)
    u = df.pivot_table(index="x2", columns="x1", values="u").values     # (ny, nx)
    return xs / D, ys / D, u / U


def main():
    os.makedirs(OUT, exist_ok=True)
    fm = model([0.0])
    rows, cl, defl = [], [], []
    for yaw in YAWS:
        x, y, u = plane(fm, yaw)
        for xd in STATIONS:
            i = int(np.argmin(abs(x - xd)))
            for yy, uu in zip(y, u[:, i]):
                rows.append({"yaw": yaw, "x_D": xd, "y_D": yy, "u_U": uu})
        for i, xd in enumerate(x):
            if xd < 1:
                continue
            deficit = np.clip(1 - u[:, i], 0, None)
            yc = float(np.sum(y * deficit) / np.sum(deficit)) if deficit.sum() > 0 else 0.0
            defl.append({"yaw": yaw, "x_D": xd, "y_centre_D": yc, "min_u_U": float(u[:, i].min())})
            if yaw == 0:
                cl.append({"x_D": xd, "u_U": float(np.interp(0.0, y, u[:, i]))})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "single_profiles.csv"), index=False)
    pd.DataFrame(cl).to_csv(os.path.join(OUT, "single_centreline.csv"), index=False)
    pd.DataFrame(defl).to_csv(os.path.join(OUT, "deflection.csv"), index=False)

    pair = model([0.0, SPACING * D])
    res = []
    for yaw in range(0, 31, 2):
        pair.set(yaw_angles=np.array([[float(yaw), 0.0]]))
        pair.run()
        p = pair.get_turbine_powers()[0] / 1e6
        res.append({"yaw": yaw, "P1_MW": p[0], "P2_MW": p[1], "P_total_MW": p.sum(),
                    "u2_U": float(pair.turbine_average_velocities[0, 1] / U)})
    pr = pd.DataFrame(res)
    pr["gain_percent"] = 100 * (pr.P_total_MW / pr.P_total_MW.iloc[0] - 1)
    pr.to_csv(os.path.join(OUT, "pair_power.csv"), index=False)
    single = model([0.0])
    single.run()
    meta = {"U": U, "TI": TI, "D": D, "hub": HUB, "spacing_D": SPACING,
            "ct_single": float(single.get_turbine_thrust_coefficients()[0, 0]),
            "power_single_MW": float(single.get_turbine_powers()[0, 0] / 1e6),
            "best_yaw": int(pr.yaw[pr.P_total_MW.idxmax()]), "best_gain_percent": float(pr.gain_percent.max())}
    json.dump(meta, open(os.path.join(OUT, "summary.json"), "w"), indent=2)
    print(json.dumps(meta, indent=2))
    print(pr.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
