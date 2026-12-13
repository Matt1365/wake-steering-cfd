"""Post-process the OpenFOAM cases and compare with FLORIS.

Writes results/openfoam/*.csv, results/summary.json and results/figures/*.png.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from wsc.sample import centreline, hub_plane, profile, rotor_average, wake_centre  # noqa: E402

RUNS = os.environ.get("WSC_RUNS", os.path.join(ROOT, "runs"))
OUT = os.path.join(ROOT, "results", "openfoam")
FIG = os.path.join(ROOT, "results", "figures")
FL = os.path.join(ROOT, "results", "floris")
C_CFD, C_FL, C_GREY = "#2563eb", "#ea580c", "#6b7280"
YAWS_S, YAWS_P = [0, 10, 20, 30], [0, 10, 20, 25, 30]
P_SINGLE_MW = 6.389                      # FLORIS power of the unyawed single turbine at 8 m/s


def style():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": 0.25, "savefig.bbox": "tight", "savefig.dpi": 150})


def case(n):
    return os.path.join(RUNS, n)


def meta(n):
    return json.load(open(os.path.join(case(n), "disk_history.json")))


def save(fig, name):
    fig.savefig(os.path.join(FIG, name))
    plt.close(fig)


def calibration(fl_cl, summary):
    runs = [("cal_h8_L25", 0.25), ("cal_h8_L10", 0.10), ("cal_h8_L07", 0.07), ("cal_h8_L05", 0.05)]
    rows = []
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw={"width_ratios": [2, 1]})
    cols = ["#94a3b8", "#60a5fa", C_CFD, "#1e3a8a"]
    for (n, L), c in zip(runs, cols):
        x, u = centreline(case(n))
        ax[0].plot(x, u, color=c, lw=1.8 if L == 0.07 else 1.2, label=f"OpenFOAM, ℓ = {L:.2f} D")
        rows.append({"length_D": L, "rotor_avg_7D": rotor_average(case(n), 7.0), "centre_7D": float(np.interp(7, x, u)),
                     "centre_10D": float(np.interp(10, x, u))})
    ax[0].plot(fl_cl.x_D, fl_cl.u_U, "--", color=C_FL, lw=1.8, label="FLORIS (Gauss)")
    ax[0].set(xlim=(-1, 13), ylim=(0.2, 1.05), xlabel="x / D", ylabel="u / U∞ on the wake axis",
              title="Single wake: ambient turbulence length scale")
    ax[0].legend(fontsize=8, loc="lower right")
    df = pd.DataFrame(rows)
    ax[1].plot(df.length_D, df.rotor_avg_7D, "o-", color=C_CFD, label="OpenFOAM")
    fl_pair = pd.read_csv(os.path.join(FL, "pair_power.csv"))
    ax[1].axhline(fl_pair.u2_U.iloc[0], color=C_FL, ls="--", label="FLORIS")
    ax[1].set(xlabel="ℓ / D", ylabel="rotor-averaged u / U∞ at 7 D", title="Calibration target")
    ax[1].legend(fontsize=8)
    save(fig, "calibration_length_scale.png")
    df.to_csv(os.path.join(OUT, "calibration.csv"), index=False)
    summary["calibration"] = {"chosen_length_D": 0.07, "rotor_avg_7D_cfd": float(df.rotor_avg_7D[df.length_D == 0.07].iloc[0]),
                              "rotor_avg_7D_floris": float(fl_pair.u2_U.iloc[0])}


def mesh_study(fl_cl, fl_pr, summary):
    runs = [("cal_h8_L07", "D/8"), ("ms_h12", "D/12"), ("ms_h16", "D/16")]
    rows = []
    fig, ax = plt.subplots(1, 4, figsize=(15, 3.8), gridspec_kw={"width_ratios": [1.8, 1, 1, 1]})
    cols = ["#93c5fd", "#3b82f6", "#1e3a8a"]
    for (n, lab), c in zip(runs, cols):
        if not os.path.exists(os.path.join(case(n), "disk_history.json")):
            continue
        m = meta(n)
        x, u = centreline(case(n))
        ax[0].plot(x, u, color=c, label=f"{lab} ({m['cells'] / 1e3:.0f}k cells)")
        g, U = hub_plane(case(n))
        for k, xd in enumerate((3, 7, 10)):
            y, up = profile(case(n), xd, g, U)
            ax[k + 1].plot(up, y, color=c)
        rows.append({"mesh": lab, "cells": m["cells"], "u_disk": m["ud"][0], "ctp_effective": m["ctp_effective"][0],
                     **{f"centre_{xd}D": float(np.interp(xd, x, u)) for xd in (3, 5, 7, 10)},
                     **{f"rotor_avg_{xd}D": rotor_average(case(n), xd) for xd in (5, 7, 10)}})
    ax[0].plot(fl_cl.x_D, fl_cl.u_U, "--", color=C_FL, label="FLORIS")
    ax[0].set(xlim=(-1, 13), ylim=(0.3, 1.05), xlabel="x / D", ylabel="u / U∞ on the wake axis", title="Mesh study")
    ax[0].legend(fontsize=8, loc="lower right")
    for k, xd in enumerate((3, 7, 10)):
        q = fl_pr[(fl_pr.yaw == 0) & (fl_pr.x_D == xd)]
        ax[k + 1].plot(q.u_U, q.y_D, "--", color=C_FL)
        ax[k + 1].set(xlim=(0.3, 1.05), ylim=(-2, 2), xlabel="u / U∞", title=f"x = {xd} D")
    ax[1].set_ylabel("y / D")
    save(fig, "mesh_study.png")
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "mesh_study.csv"), index=False)
    summary["mesh_study"] = df.round(4).to_dict(orient="records")


def single_yaw(fl_def, summary):
    rows, prof = [], []
    fig, ax = plt.subplots(len(YAWS_S), 1, figsize=(10, 9.5), sharex=True)
    for k, yaw in enumerate(YAWS_S):
        n = f"single_yaw{yaw}_h8"
        g, U = hub_plane(case(n))
        im = ax[k].pcolormesh(g["x"], g["y"], U[..., 0], cmap="RdYlBu_r", vmin=0.45, vmax=1.05, shading="auto",
                              rasterized=True)
        xs = g["x"][(g["x"] > 1) & (g["x"] < 15)]
        yc = [wake_centre(*profile(case(n), xd, g, U)) for xd in xs]
        ax[k].plot(xs, yc, color="k", lw=1.3, label="wake centre, OpenFOAM")
        q = fl_def[fl_def.yaw == yaw]
        ax[k].plot(q.x_D, q.y_centre_D, "--", color="w", lw=1.3, label="wake centre, FLORIS")
        t = np.radians(yaw)
        ax[k].plot([0.5 * np.sin(t), -0.5 * np.sin(t)], [-0.5 * np.cos(t), 0.5 * np.cos(t)], color="k", lw=3)
        ax[k].set(xlim=(-2, 15), ylim=(-2, 2), ylabel="y / D", aspect="equal")
        ax[k].set_title(f"yaw {yaw}°", fontsize=9, loc="left")
        for xd, y_c in zip(xs, yc):
            rows.append({"yaw": yaw, "x_D": float(xd), "y_centre_D": float(y_c)})
        for xd in (3, 5, 7, 10):
            y, u = profile(case(n), xd, g, U)
            prof += [{"yaw": yaw, "x_D": xd, "y_D": float(a), "u_U": float(b)} for a, b in zip(y, u)]
    ax[0].legend(fontsize=8, loc="upper right")
    ax[-1].set_xlabel("x / D")
    fig.colorbar(im, ax=ax, shrink=0.6, label="u / U∞ at hub height")
    save(fig, "single_yaw_planes.png")
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "deflection.csv"), index=False)
    pd.DataFrame(prof).to_csv(os.path.join(OUT, "single_profiles.csv"), index=False)
    x0, u0 = centreline(case("single_yaw0_h8"))
    pd.DataFrame({"x_D": x0, "u_U": u0}).to_csv(os.path.join(OUT, "single_yaw0_h8_centreline.csv"), index=False)

    fig, ax = plt.subplots(figsize=(6.5, 4))
    cols = {10: "#93c5fd", 20: "#3b82f6", 30: "#1e3a8a"}
    for yaw in (10, 20, 30):
        q = df[df.yaw == yaw]
        ax.plot(q.x_D, -q.y_centre_D, color=cols[yaw], lw=2, label=f"OpenFOAM, γ = {yaw}°")
        f = fl_def[(fl_def.yaw == yaw) & (fl_def.x_D <= 15)]
        ax.plot(f.x_D, -f.y_centre_D, "--", color=cols[yaw], lw=1.4, label=f"FLORIS, γ = {yaw}°")
    ax.set(xlim=(0, 14), xlabel="x / D", ylabel="lateral wake deflection −y_c / D",
           title="Wake deflection behind a yawed rotor")
    ax.legend(fontsize=7.5, ncol=2)
    save(fig, "deflection.png")
    summary["deflection_7D"] = {str(yaw): {"openfoam": float(-np.interp(7, df[df.yaw == yaw].x_D, df[df.yaw == yaw].y_centre_D)),
                                           "floris": float(-np.interp(7, fl_def[fl_def.yaw == yaw].x_D, fl_def[fl_def.yaw == yaw].y_centre_D))}
                                for yaw in (10, 20, 30)}
    summary["single_power_yaw"] = {str(yaw): (meta(f"single_yaw{yaw}_h8")["ud"][0] / meta("single_yaw0_h8")["ud"][0]) ** 3
                                   for yaw in YAWS_S}


def pair(summary):
    fl = pd.read_csv(os.path.join(FL, "pair_power.csv"))
    ref = meta("single_yaw0_h8")["ud"][0]
    rows = []
    for yaw in YAWS_P:
        n = f"pair_yaw{yaw}_h8"
        if not os.path.exists(os.path.join(case(n), "disk_history.json")):
            continue
        ud = meta(n)["ud"]
        p = [P_SINGLE_MW * (u / ref) ** 3 for u in ud]
        rows.append({"yaw": yaw, "ud1": ud[0], "ud2": ud[1], "P1_MW": p[0], "P2_MW": p[1], "P_total_MW": sum(p)})
    df = pd.DataFrame(rows)
    df["gain_percent"] = 100 * (df.P_total_MW / df.P_total_MW.iloc[0] - 1)
    df.to_csv(os.path.join(OUT, "pair_power.csv"), index=False)
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.9))
    ax[0].plot(df.yaw, df.P1_MW, "o-", color=C_CFD, label="T1 (yawed), OpenFOAM")
    ax[0].plot(df.yaw, df.P2_MW, "s-", color="#1e3a8a", label="T2 (downstream), OpenFOAM")
    ax[0].plot(fl.yaw, fl.P1_MW, "--", color=C_FL, label="T1, FLORIS")
    ax[0].plot(fl.yaw, fl.P2_MW, ":", color=C_FL, label="T2, FLORIS")
    ax[0].set(xlabel="yaw angle of T1 [deg]", ylabel="power [MW]", title="Turbine power, 7 D spacing, 8 m/s")
    ax[0].legend(fontsize=8)
    ax[1].plot(df.yaw, df.gain_percent, "o-", color=C_CFD, lw=2, label="OpenFOAM (actuator disk, RANS)")
    ax[1].plot(fl.yaw, fl.gain_percent, "--", color=C_FL, lw=2, label="FLORIS (Gauss-curl hybrid)")
    ax[1].axhline(0, color=C_GREY, lw=0.8)
    ax[1].set(xlabel="yaw angle of T1 [deg]", ylabel="change of total power [%]", title="Wake steering gain")
    ax[1].legend(fontsize=8)
    save(fig, "pair_power.png")
    best = df.loc[df.gain_percent.idxmax()]
    summary["pair"] = {"openfoam": df.round(4).to_dict(orient="records"),
                       "best_yaw_openfoam": int(best.yaw), "best_gain_openfoam": float(best.gain_percent),
                       "best_yaw_floris": int(fl.yaw[fl.gain_percent.idxmax()]),
                       "best_gain_floris": float(fl.gain_percent.max()),
                       "P2_over_P1_yaw0": {"openfoam": float(df.P2_MW.iloc[0] / df.P1_MW.iloc[0]),
                                           "floris": float(fl.P2_MW.iloc[0] / fl.P1_MW.iloc[0])}}

    # mesh sensitivity of the steering gain (D/12 at 0 and 20 deg)
    try:
        r12 = [meta(f"pair_yaw{y}_h12")["ud"] for y in (0, 20)]
        r8 = [df[df.yaw == y][["ud1", "ud2"]].values[0] for y in (0, 20)]
        tot = lambda u: u[0] ** 3 + u[1] ** 3  # noqa: E731
        summary["pair_mesh_check"] = {"gain20_h8": 100 * (tot(r8[1]) / tot(r8[0]) - 1),
                                      "gain20_h12": 100 * (tot(r12[1]) / tot(r12[0]) - 1),
                                      "P2_over_P1_yaw0_h8": float((r8[0][1] / r8[0][0]) ** 3),
                                      "P2_over_P1_yaw0_h12": float((r12[0][1] / r12[0][0]) ** 3)}
    except FileNotFoundError:
        pass
    fig, ax = plt.subplots(2, 1, figsize=(10, 4.8), sharex=True)
    for k, yaw in enumerate((0, int(best.yaw))):
        g, U = hub_plane(case(f"pair_yaw{yaw}_h8"))
        im = ax[k].pcolormesh(g["x"], g["y"], U[..., 0], cmap="RdYlBu_r", vmin=0.35, vmax=1.05, shading="auto",
                              rasterized=True)
        t = np.radians(yaw)
        ax[k].plot([0.5 * np.sin(t), -0.5 * np.sin(t)], [-0.5 * np.cos(t), 0.5 * np.cos(t)], color="k", lw=3)
        ax[k].plot([7, 7], [-0.5, 0.5], color="k", lw=3)
        r = df[df.yaw == yaw].iloc[0]
        ax[k].set(xlim=(-2, 16), ylim=(-1.8, 1.8), ylabel="y / D", aspect="equal")
        ax[k].set_title(f"T1 yaw {yaw}°: P1 = {r.P1_MW:.2f} MW, P2 = {r.P2_MW:.2f} MW, total {r.P_total_MW:.2f} MW",
                        fontsize=9, loc="left")
    ax[-1].set_xlabel("x / D")
    fig.colorbar(im, ax=ax, shrink=0.8, label="u / U∞ at hub height")
    save(fig, "pair_planes.png")


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(FIG, exist_ok=True)
    style()
    fl_cl = pd.read_csv(os.path.join(FL, "single_centreline.csv"))
    fl_pr = pd.read_csv(os.path.join(FL, "single_profiles.csv"))
    fl_def = pd.read_csv(os.path.join(FL, "deflection.csv"))
    summary = {}
    calibration(fl_cl, summary)
    mesh_study(fl_cl, fl_pr, summary)
    single_yaw(fl_def, summary)
    pair(summary)
    json.dump(summary, open(os.path.join(ROOT, "results", "summary.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("mesh_study",)}, indent=1)[:3000])


if __name__ == "__main__":
    main()
