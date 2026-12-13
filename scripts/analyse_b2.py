"""Phase B2 (atmospheric boundary layer) post-processing and comparison with phase B1 and FLORIS.

Writes results/b2/*.csv, results/b2/summary_b2.json and results/figures/b2_*.png.
"""
import json
import math
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from wsc import abl  # noqa: E402
from wsc.field import as_grid, grid, read_field  # noqa: E402

RUNS = os.environ.get("WSC_RUNS", os.path.join(ROOT, "runs"))
OUT = os.path.join(ROOT, "results", "b2")
FIG = os.path.join(ROOT, "results", "figures")
C1, C2, CF, CFS = "#93c5fd", "#1d4ed8", "#ea580c", "#9a3412"
YAWS_S, YAWS_P = [0, 10, 20, 30], [0, 10, 20, 25, 30]
ZH = abl.Z_HUB


def style():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": 0.25, "savefig.bbox": "tight", "savefig.dpi": 150})


def save(fig, name):
    fig.savefig(os.path.join(FIG, f"b2_{name}.png"))
    plt.close(fig)
    print("wrote", name)


def case(n):
    return os.path.join(RUNS, n)


def meta(n):
    return json.load(open(os.path.join(case(n), "disk_history.json")))


def field(n, name="U"):
    g = grid(case(n))
    return g, as_grid(read_field(case(n), name), g)


def at_height(g, V, z):
    k = np.searchsorted(g["z"], z) - 1
    w = (z - g["z"][k]) / (g["z"][k + 1] - g["z"][k])
    return (1 - w) * V[k] + w * V[k + 1]


def wake_centre(y, u_def):
    d = np.clip(u_def, 0, None)
    return float(np.sum(y * d) / np.sum(d)) if d.sum() > 0 else 0.0


def inflow_check(summary):
    g, U = field("abl_empty_h8")
    _, K = field("abl_empty_h8", "k")
    ustar, z0 = abl.log_law()
    zz = np.linspace(0.005, 3.0, 300)
    Ua, ka, _ = abl.profiles(zz, ustar, z0)
    j = int(np.argmin(abs(g["y"])))
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
    ax[0].plot(Ua, zz, "k--", lw=1.5, label="log law (inflow)")
    ax[1].plot(100 * np.sqrt(2 * ka / 3) / abl.profiles(zz, ustar, z0)[0], zz, "k--", lw=1.5, label="inflow")
    cols = ["#bfdbfe", "#60a5fa", "#2563eb", "#1e3a8a"]
    rows = []
    for xd, c in zip((-4.5, 0, 7, 15), cols):
        i = int(np.argmin(abs(g["x"] - xd)))
        u = U[:, j, i, 0]
        ti = 100 * np.sqrt(2 * K[:, j, i] / 3) / u
        ax[0].plot(u, g["z"], color=c, lw=1.8, label=f"x = {xd:g} D")
        ax[1].plot(ti, g["z"], color=c, lw=1.8, label=f"x = {xd:g} D")
        uh = float(np.interp(ZH, g["z"], u))
        tih = float(np.interp(ZH, g["z"], ti))
        rows.append({"x_D": xd, "U_hub": uh, "TI_hub_percent": tih})
    for a in ax:
        a.axhline(ZH, color="#9ca3af", ls=":", lw=1)
        a.axhspan(ZH - 0.5, ZH + 0.5, color="#fef3c7", alpha=0.5, lw=0)
    ax[0].set(xlim=(0.4, 1.3), ylim=(0, 3), xlabel="u / U_hub", ylabel="z / D", title="Velocity, empty domain")
    ax[1].set(xlim=(0, 15), xlabel="turbulence intensity [%]", title="Turbulence intensity, empty domain")
    ax[0].legend(fontsize=8, loc="upper left")
    ax[1].text(0.5, ZH + 0.52, "rotor", fontsize=8)
    save(fig, "inflow")
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "empty_domain.csv"), index=False)
    summary["empty_domain"] = df.round(4).to_dict(orient="records")
    summary["log_law"] = {"ustar": ustar, "z0_D": z0, "z0_m": z0 * abl.D_M,
                          "shear_exponent": abl.shear_exponent(ustar, z0)}
    return ustar, z0


def single(summary, fl_def_b1):
    planes = {}
    ref = meta("abl_single_yaw0_h8")["ud"][0]
    rows, defl, prof = [], [], []
    ge, Ue = field("abl_empty_h8")
    ue_hub = at_height(ge, Ue, ZH)[..., 0]
    for yaw in YAWS_S:
        n = f"abl_single_yaw{yaw}_h8"
        m = meta(n)
        g, U = field(n)
        uh = at_height(g, U, ZH)[..., 0]
        planes[yaw] = (g, uh)
        rows.append({"yaw": yaw, "ud": m["ud"][0], "P_rel": (m["ud"][0] / ref) ** 3, "ct_ref": m["ct_inf"][0]})
        deficit = ue_hub - uh                                      # deficit relative to the undisturbed ABL
        for i, xd in enumerate(g["x"]):
            if 1 <= xd <= 15:
                sel = abs(g["y"]) < 3.5
                defl.append({"yaw": yaw, "x_D": float(xd), "y_centre_D": wake_centre(g["y"][sel], deficit[sel, i])})
    df = pd.DataFrame(rows)
    df["p_exponent"] = [float("nan") if y == 0 else math.log(p) / math.log(math.cos(math.radians(y)))
                        for y, p in zip(df.yaw, df.P_rel)]
    df.to_csv(os.path.join(OUT, "single.csv"), index=False)
    dd = pd.DataFrame(defl)
    dd.to_csv(os.path.join(OUT, "deflection.csv"), index=False)
    summary["single"] = df.round(4).to_dict(orient="records")
    b1 = pd.read_csv(os.path.join(ROOT, "results", "openfoam", "deflection.csv"))
    summary["deflection_7D"] = {str(y): {"b2": float(-np.interp(7, dd[dd.yaw == y].x_D, dd[dd.yaw == y].y_centre_D)),
                                         "b1": float(-np.interp(7, b1[b1.yaw == y].x_D, b1[b1.yaw == y].y_centre_D)),
                                         "floris": float(-np.interp(7, fl_def_b1[fl_def_b1.yaw == y].x_D,
                                                                    fl_def_b1[fl_def_b1.yaw == y].y_centre_D))}
                                for y in (10, 20, 30)}

    fig, ax = plt.subplots(len(YAWS_S), 1, figsize=(10, 9.5), sharex=True)
    for k, yaw in enumerate(YAWS_S):
        g, uh = planes[yaw]
        im = ax[k].pcolormesh(g["x"], g["y"], uh, cmap="RdYlBu_r", vmin=0.45, vmax=1.05, shading="auto", rasterized=True)
        q = dd[dd.yaw == yaw]
        ax[k].plot(q.x_D, q.y_centre_D, color="k", lw=1.3, label="wake centre, B2 (ABL)")
        q1 = b1[b1.yaw == yaw]
        ax[k].plot(q1.x_D, q1.y_centre_D, "--", color="w", lw=1.3, label="wake centre, B1 (uniform)")
        t = np.radians(yaw)
        ax[k].plot([0.5 * np.sin(t), -0.5 * np.sin(t)], [-0.5 * np.cos(t), 0.5 * np.cos(t)], color="k", lw=3)
        ax[k].set(xlim=(-2, 15), ylim=(-2, 2), ylabel="y / D", aspect="equal")
        ax[k].set_title(f"yaw {yaw}°", fontsize=9, loc="left")
        ax[k].grid(False)
    ax[0].legend(fontsize=8, loc="upper right")
    ax[-1].set_xlabel("x / D")
    fig.colorbar(im, ax=ax, shrink=0.6, label="u / U_hub at hub height")
    save(fig, "single_planes")

    # vertical plane through the rotor axis, yaw 0, and cross-sections at yaw 30
    g, U = field("abl_single_yaw0_h8")
    j = int(np.argmin(abs(g["y"])))
    fig, ax = plt.subplots(figsize=(10, 3.2))
    im = ax.pcolormesh(g["x"], g["z"], U[:, j, :, 0], cmap="RdYlBu_r", vmin=0.4, vmax=1.15, shading="auto", rasterized=True)
    ax.plot([0, 0], [ZH - 0.5, ZH + 0.5], color="k", lw=3)
    ax.set(xlim=(-2, 15), ylim=(0, 2), aspect="equal", xlabel="x / D", ylabel="z / D",
           title="Vertical plane through the rotor axis, yaw 0°, ABL inflow")
    ax.grid(False)
    fig.colorbar(im, ax=ax, shrink=0.8, label="u / U_hub")
    save(fig, "vertical_plane")

    xs = (2, 5, 8, 11)
    fig, ax = plt.subplots(2, len(xs), figsize=(13, 5.4))
    for r, yaw in enumerate((0, 30)):
        g, U = field(f"abl_single_yaw{yaw}_h8")
        jy, kz = abs(g["y"]) < 1.8, g["z"] < 1.6
        for c, xd in enumerate(xs):
            i = int(np.argmin(abs(g["x"] - xd)))
            d = (Ue[np.ix_(kz, jy)][:, :, i, 0] - U[np.ix_(kz, jy)][:, :, i, 0])
            im = ax[r, c].pcolormesh(g["y"][jy], g["z"][kz], d, cmap="viridis", vmin=0, vmax=0.45, shading="gouraud",
                                     rasterized=True)
            ax[r, c].add_patch(plt.Circle((0, ZH), 0.5, fill=False, ls="--", color="w", lw=0.8))
            ax[r, c].set(xlim=(-1.8, 1.8), ylim=(0, 1.6), aspect="equal")
            ax[r, c].grid(False)
            if r == 0:
                ax[r, c].set_title(f"x = {xd} D")
            if c == 0:
                ax[r, c].set_ylabel(f"yaw {yaw}°\nz / D")
            if r == 1:
                ax[r, c].set_xlabel("y / D")
    fig.colorbar(im, ax=ax, shrink=0.7, label="velocity deficit (u_ABL − u) / U_hub")
    save(fig, "cross_sections")
    return df, dd


def floris_shear(alpha):
    import floris_reference as F
    rows = []
    pair = F.model([0.0, F.SPACING * F.D], shear=alpha)
    for yaw in range(0, 31, 2):
        pair.set(yaw_angles=np.array([[float(yaw), 0.0]]))
        pair.run()
        p = pair.get_turbine_powers()[0] / 1e6
        rows.append({"yaw": yaw, "P1_MW": p[0], "P2_MW": p[1], "P_total_MW": p.sum()})
    df = pd.DataFrame(rows)
    df["gain_percent"] = 100 * (df.P_total_MW / df.P_total_MW.iloc[0] - 1)
    df.to_csv(os.path.join(ROOT, "results", "floris", "pair_power_shear.csv"), index=False)
    return df


def pair(summary, flsh):
    fl = pd.read_csv(os.path.join(ROOT, "results", "floris", "pair_power.csv"))
    b1 = pd.read_csv(os.path.join(ROOT, "results", "openfoam", "pair_power.csv"))
    ref = meta("abl_single_yaw0_h8")["ud"][0]
    p_free = float(flsh.P1_MW.iloc[0])
    rows = []
    for yaw in YAWS_P:
        n = f"abl_pair_yaw{yaw}_h8"
        if not os.path.exists(os.path.join(case(n), "disk_history.json")):
            continue
        ud = meta(n)["ud"]
        p = [p_free * (u / ref) ** 3 for u in ud]
        rows.append({"yaw": yaw, "ud1": ud[0], "ud2": ud[1], "P1_MW": p[0], "P2_MW": p[1], "P_total_MW": sum(p)})
    df = pd.DataFrame(rows)
    df["gain_percent"] = 100 * (df.P_total_MW / df.P_total_MW.iloc[0] - 1)
    df.to_csv(os.path.join(OUT, "pair_power.csv"), index=False)
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4))
    ax[0].plot(b1.yaw, b1.P2_MW / b1.P1_MW.iloc[0], "o-", color=C1, label="OpenFOAM B1 (uniform)")
    ax[0].plot(df.yaw, df.P2_MW / df.P1_MW.iloc[0], "s-", color=C2, label="OpenFOAM B2 (ABL)")
    ax[0].plot(fl.yaw, fl.P2_MW / fl.P1_MW.iloc[0], "--", color=CF, label="FLORIS, no shear")
    ax[0].plot(flsh.yaw, flsh.P2_MW / flsh.P1_MW.iloc[0], ":", color=CFS, lw=2, label="FLORIS, shear α = 0.10")
    ax[0].set(xlabel="yaw angle of T1 [deg]", ylabel="P2 / P1(γ = 0)", title="Power of the downstream turbine")
    ax[0].legend(fontsize=8)
    ax[1].plot(b1.yaw, b1.gain_percent, "o-", color=C1, lw=2, label="OpenFOAM B1 (uniform)")
    ax[1].plot(df.yaw, df.gain_percent, "s-", color=C2, lw=2, label="OpenFOAM B2 (ABL)")
    ax[1].plot(fl.yaw, fl.gain_percent, "--", color=CF, lw=1.8, label="FLORIS, no shear")
    ax[1].plot(flsh.yaw, flsh.gain_percent, ":", color=CFS, lw=2, label="FLORIS, shear α = 0.10")
    ax[1].axhline(0, color="#9ca3af", lw=0.8)
    ax[1].set(xlabel="yaw angle of T1 [deg]", ylabel="change of total power [%]", title="Wake steering gain")
    ax[1].legend(fontsize=8)
    save(fig, "pair_power")
    best = df.loc[df.gain_percent.idxmax()]
    summary["pair"] = {"b2": df.round(4).to_dict(orient="records"), "best_yaw_b2": int(best.yaw),
                       "best_gain_b2": float(best.gain_percent),
                       "best_yaw_floris_shear": int(flsh.yaw[flsh.gain_percent.idxmax()]),
                       "best_gain_floris_shear": float(flsh.gain_percent.max()),
                       "P2_over_P1_yaw0_b2": float(df.P2_MW.iloc[0] / df.P1_MW.iloc[0]),
                       "P2_over_P1_yaw0_floris_shear": float(flsh.P2_MW.iloc[0] / flsh.P1_MW.iloc[0])}
    try:
        r12 = [meta(f"abl_pair_yaw{y}_h12")["ud"] for y in (0, 20)]
        tot = lambda u: u[0] ** 3 + u[1] ** 3  # noqa: E731
        r8 = [df[df.yaw == y][["ud1", "ud2"]].values[0] for y in (0, 20)]
        summary["pair_mesh_check"] = {"gain20_h8": 100 * (tot(r8[1]) / tot(r8[0]) - 1),
                                      "gain20_h12": 100 * (tot(r12[1]) / tot(r12[0]) - 1)}
    except (FileNotFoundError, IndexError):
        pass

    fig, ax = plt.subplots(2, 1, figsize=(10, 4.8), sharex=True)
    for k, yaw in enumerate((0, int(best.yaw))):
        g, U = field(f"abl_pair_yaw{yaw}_h8")
        uh = at_height(g, U, ZH)[..., 0]
        im = ax[k].pcolormesh(g["x"], g["y"], uh, cmap="RdYlBu_r", vmin=0.35, vmax=1.05, shading="auto", rasterized=True)
        t = np.radians(yaw)
        ax[k].plot([0.5 * np.sin(t), -0.5 * np.sin(t)], [-0.5 * np.cos(t), 0.5 * np.cos(t)], color="k", lw=3)
        ax[k].plot([7, 7], [-0.5, 0.5], color="k", lw=3)
        r = df[df.yaw == yaw].iloc[0]
        ax[k].set(xlim=(-2, 16), ylim=(-1.8, 1.8), ylabel="y / D", aspect="equal")
        ax[k].set_title(f"ABL, T1 yaw {yaw}°: P1 = {r.P1_MW:.2f} MW, P2 = {r.P2_MW:.2f} MW, total {r.P_total_MW:.2f} MW",
                        fontsize=9, loc="left")
        ax[k].grid(False)
    ax[-1].set_xlabel("x / D")
    fig.colorbar(im, ax=ax, shrink=0.8, label="u / U_hub at hub height")
    save(fig, "pair_planes")
    return df


def deflection_compare(summary, dd, fl_def):
    b1 = pd.read_csv(os.path.join(ROOT, "results", "openfoam", "deflection.csv"))
    fig, ax = plt.subplots(figsize=(7, 4.2))
    cols = {10: "#93c5fd", 20: "#3b82f6", 30: "#1e3a8a"}
    for yaw in (10, 20, 30):
        ax.plot(b1[b1.yaw == yaw].x_D, -b1[b1.yaw == yaw].y_centre_D, "--", color=cols[yaw], lw=1.4)
        ax.plot(dd[dd.yaw == yaw].x_D, -dd[dd.yaw == yaw].y_centre_D, "-", color=cols[yaw], lw=2.2,
                label=f"γ = {yaw}°")
        f = fl_def[(fl_def.yaw == yaw) & (fl_def.x_D <= 15)]
        ax.plot(f.x_D, -f.y_centre_D, ":", color=cols[yaw], lw=1.6)
    ax.plot([], [], "k-", lw=2.2, label="B2 (ABL)")
    ax.plot([], [], "k--", lw=1.4, label="B1 (uniform)")
    ax.plot([], [], "k:", lw=1.6, label="FLORIS (no shear)")
    ax.set(xlim=(0, 14), xlabel="x / D", ylabel="lateral wake deflection −y_c / D", title="Wake deflection at hub height")
    ax.legend(fontsize=8, ncol=2)
    save(fig, "deflection")


def main():
    os.makedirs(OUT, exist_ok=True)
    style()
    summary = {}
    ustar, z0 = inflow_check(summary)
    fl_def = pd.read_csv(os.path.join(ROOT, "results", "floris", "deflection.csv"))
    df_s, dd = single(summary, fl_def)
    deflection_compare(summary, dd, fl_def)
    flsh = floris_shear(summary["log_law"]["shear_exponent"])
    pair(summary, flsh)
    json.dump(summary, open(os.path.join(OUT, "summary_b2.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("single",)}, indent=1)[:2500])


if __name__ == "__main__":
    main()
