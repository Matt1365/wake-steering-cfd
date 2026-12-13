"""Additional figures for the thesis-style report (phase B1). Writes results/figures/report_*.png."""
import json
import math
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from wsc.field import as_grid, cell_volumes, grid, read_field  # noqa: E402
from wsc.disk import kernel, normal  # noqa: E402
from wsc.sample import hub_plane, profile  # noqa: E402

RUNS = os.environ.get("WSC_RUNS", os.path.join(ROOT, "runs"))
FIG = os.path.join(ROOT, "results", "figures")
FL = os.path.join(ROOT, "results", "floris")
C_CFD, C_FL = "#2563eb", "#ea580c"
BLUES = {0: "#bfdbfe", 10: "#93c5fd", 20: "#3b82f6", 25: "#1d4ed8", 30: "#1e3a8a"}


def style():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": 0.25, "savefig.bbox": "tight", "savefig.dpi": 150})


def save(fig, name):
    fig.savefig(os.path.join(FIG, f"report_{name}.png"))
    plt.close(fig)
    print("wrote", name)


def case(n):
    return os.path.join(RUNS, n)


def momentum_theory():
    a = np.linspace(0, 0.5, 200)
    ct, cp = 4 * a * (1 - a), 4 * a * (1 - a) ** 2
    ctp = 4 * a / (1 - a)
    a0 = 0.5 * (1 - math.sqrt(1 - 0.778))
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    ax[0].plot(a, ct, color=C_CFD, lw=2, label="C_T = 4a(1−a)")
    ax[0].plot(a, cp, color=C_FL, lw=2, label="C_P = 4a(1−a)²")
    ax[0].axvline(1 / 3, color="#9ca3af", ls=":", lw=1)
    ax[0].text(0.34, 0.30, "Betz: a = 1/3,\nC_P = 16/27", fontsize=8)
    ax[0].plot([a0], [0.778], "o", ms=8, color=C_CFD, mec="k")
    ax[0].annotate(f"IEA 15 MW at 8 m/s\nC_T = 0.778, a = {a0:.3f}", (a0, 0.778), (0.04, 0.85), fontsize=8,
                   arrowprops=dict(arrowstyle="->", lw=0.8))
    ax[0].set(xlabel="axial induction factor a", ylabel="coefficient", xlim=(0, 0.5), ylim=(0, 1.05),
              title="One-dimensional momentum theory")
    ax[0].legend(fontsize=8, loc="center right")
    ax[1].plot(a, ctp, color=C_CFD, lw=2, label="C_T′ = 4a/(1−a)")
    ax[1].plot([a0], [4 * a0 / (1 - a0)], "o", ms=8, color=C_CFD, mec="k")
    for ctp_m, lab, c in ((1.298, "calibrated D/8", "#93c5fd"), (1.335, "calibrated D/12", "#3b82f6"),
                          (1.353, "calibrated D/16", "#1e3a8a")):
        ax[1].axhline(ctp_m, color=c, ls="--", lw=1, label=f"C_T′ {lab} = {ctp_m:.3f}")
    ax[1].set(xlabel="axial induction factor a", ylabel="disk-based thrust coefficient C_T′", xlim=(0, 0.5),
              ylim=(0, 4), title="Thrust referred to the disk velocity")
    ax[1].legend(fontsize=7.5, loc="upper left")
    save(fig, "momentum_theory")


def domain():
    fig, ax = plt.subplots(2, 1, figsize=(11, 6.2), gridspec_kw={"height_ratios": [8, 3.6]})
    for a_, (y0, y1, lab) in zip(ax, ((-4, 4, "y / D"), (0, 3, "z / D"))):
        a_.add_patch(Rectangle((-5, y0), 25, y1 - y0, fill=False, lw=1.5))
        core = (-1.5, 1.5) if lab == "y / D" else (0, 1)
        a_.add_patch(Rectangle((-1, core[0]), 17, core[1] - core[0], color="#dbeafe", lw=0))
        a_.text(15.8, core[1] - 0.25, "uniform core, cell size h", ha="right", fontsize=8, color="#1e40af")
        for xt in (0, 7):
            a_.plot([xt, xt], [-0.5, 0.5] if lab == "y / D" else [0, 0.5], color="k", lw=3)
        a_.set(xlim=(-6, 21), ylim=(y0 - 0.6, y1 + 0.6), ylabel=lab, aspect="equal")
        a_.grid(False)
        a_.annotate("", (-3.5, (y0 + y1) / 2), (-5.8, (y0 + y1) / 2), arrowprops=dict(arrowstyle="-|>", lw=1.5))
    ax[0].text(-5.9, 0.9, "inlet\nU = 8 m/s\nTI = 6 %", fontsize=8)
    ax[0].text(20.2, -0.5, "outlet\np = 0", fontsize=8)
    ax[0].text(5, 4.15, "side: slip", fontsize=8)
    ax[0].text(5, -4.5, "side: slip", fontsize=8)
    ax[0].text(0.1, -0.85, "T1", fontsize=9, weight="bold")
    ax[0].text(7.1, -0.85, "T2", fontsize=9, weight="bold")
    ax[0].set_title("Computational domain (phase B1), top view and side view, lengths in rotor diameters D = 242 m",
                    fontsize=10)
    ax[1].text(5, -0.45, "symmetry plane through the hubs (z = 0)", fontsize=8)
    ax[1].text(5, 3.1, "top: slip", fontsize=8)
    ax[1].set_xlabel("x / D")
    save(fig, "domain")


def mesh_views():
    g = grid(case("single_yaw0_h8"))
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"width_ratios": [2.2, 1]})
    for xf in g["xf"]:
        ax[0].plot([xf, xf], [g["yf"][0], g["yf"][-1]], color="#1e3a8a", lw=0.25)
    for yf in g["yf"]:
        ax[0].plot([g["xf"][0], g["xf"][-1]], [yf, yf], color="#1e3a8a", lw=0.25)
    ax[0].plot([0, 0], [-0.5, 0.5], color="#dc2626", lw=2.5)
    ax[0].plot([7, 7], [-0.5, 0.5], color="#dc2626", lw=2.5)
    ax[0].set(xlim=(-5, 20), ylim=(-4, 4), aspect="equal", xlabel="x / D", ylabel="y / D",
              title=f"Hub plane of mesh D/8 ({len(g['x'])} × {len(g['y'])} × {len(g['z'])} cells)")
    ax[0].grid(False)
    for zf in g["zf"]:
        ax[1].plot([g["yf"][0], g["yf"][-1]], [zf, zf], color="#1e3a8a", lw=0.3)
    for yf in g["yf"]:
        ax[1].plot([yf, yf], [g["zf"][0], g["zf"][-1]], color="#1e3a8a", lw=0.3)
    th = np.linspace(0, np.pi, 100)
    ax[1].plot(0.5 * np.cos(th), 0.5 * np.sin(th), color="#dc2626", lw=2)
    ax[1].set(xlim=(-4, 4), ylim=(0, 3), aspect="equal", xlabel="y / D", ylabel="z / D", title="Cross-section x = 0")
    ax[1].grid(False)
    save(fig, "mesh_views")


def kernel_figure():
    g = grid(case("single_yaw0_h8"))
    V = cell_volumes(g)
    nz, ny, nx = g["shape"]
    yaws = np.arange(0, 31, 1)
    stair, kern = [], []
    Z, Y, X = np.meshgrid(g["z"], g["y"], g["x"], indexing="ij")
    for yaw in yaws:
        n = normal(yaw)
        s = X * n[0] + Y * n[1]
        r = np.sqrt((-X * n[1] + Y * n[0]) ** 2 + Z ** 2)
        inside = (abs(s) <= 0.125) & (r <= 0.5)                 # cylinderToCell criterion, thickness 2h
        stair.append(V.reshape(nz, ny, nx)[inside].sum())
        c, w = kernel(g, 0, 0, yaw, 0.125)
        kern.append((w * V[c]).sum())
    stair, kern = np.array(stair), np.array(kern)
    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8), gridspec_kw={"width_ratios": [1, 1, 1.2]})
    for a_, yaw in zip(ax[:2], (0, 30)):
        c, w = kernel(g, 0, 0, yaw, 0.125)
        W = np.zeros(nx * ny * nz)
        W[c] = w
        W = W.reshape(nz, ny, nx)[0]
        a_.pcolormesh(g["xf"], g["yf"], W, cmap="Blues", vmin=0, vmax=1, shading="flat")
        t = np.radians(yaw)
        a_.plot([0.5 * np.sin(t), -0.5 * np.sin(t)], [-0.5 * np.cos(t), 0.5 * np.cos(t)], color="#dc2626", lw=1.5)
        a_.set(xlim=(-0.8, 0.8), ylim=(-0.8, 0.8), aspect="equal", xlabel="x / D", ylabel="y / D",
               title=f"force kernel at hub height, yaw {yaw}°")
        a_.grid(False)
    ax[2].plot(yaws, stair / stair[0], "s-", color="#9ca3af", ms=3, label="stair-stepped cylinder of cells")
    ax[2].plot(yaws, kern / kern[0], "o-", color=C_CFD, ms=3, label="smooth kernel (this work)")
    ax[2].set(xlabel="yaw angle [deg]", ylabel="disk volume / volume at 0°", ylim=(0.8, 1.2),
              title="Representation of a yawed disk, mesh D/8")
    ax[2].legend(fontsize=8)
    save(fig, "kernel")
    return {"stair_range": [float(stair.min() / stair[0]), float(stair.max() / stair[0])],
            "kernel_range": [float(kern.min() / kern[0]), float(kern.max() / kern[0])]}


def residuals(log_files):
    it, ux, k = [], [], []
    n = 0
    for f in log_files:
        for line in open(f):
            if line.startswith("Time ="):
                n += 1
            m = re.search(r"Solving for (Ux|k), Initial residual = ([0-9.eE+-]+)", line)
            if m:
                (ux if m.group(1) == "Ux" else k).append((n, float(m.group(2))))
    return np.array(ux), np.array(k)


def convergence():
    c = case("pair_yaw25_h8")
    h = json.load(open(os.path.join(c, "disk_history.json")))["history"]
    logs = sorted([os.path.join(c, f) for f in os.listdir(c) if f.startswith("log.simpleFoam.")],
                  key=lambda s: int(s.rsplit(".", 1)[1]))
    ux, k = residuals(logs)
    fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
    ax[0].semilogy(ux[:, 0], ux[:, 1], color=C_CFD, lw=0.8, label="U_x")
    ax[0].semilogy(k[:, 0], k[:, 1], color=C_FL, lw=0.8, label="k")
    for e in h:
        ax[0].axvline(e["iter"], color="#9ca3af", lw=0.5)
    ax[0].set(xlabel="iteration", ylabel="initial residual", title="Solver residuals, pair at yaw 25° (grey: thrust updates)")
    ax[0].legend(fontsize=8)
    steps = [e["step"] for e in h]
    ax[1].plot(steps, [e["T_new"][0] / h[-1]["T_new"][0] for e in h], "o-", color=C_CFD, label="T1 / final")
    ax[1].plot(steps, [e["T_new"][1] / h[-1]["T_new"][1] for e in h], "s-", color="#1e3a8a", label="T2 / final")
    ax2 = ax[1].twinx()
    ax2.semilogy(steps, [e["change"] for e in h], "^--", color=C_FL, label="relative thrust change")
    ax2.set_ylabel("relative change between updates", color=C_FL)
    ax2.grid(False)
    ax[1].set(xlabel="outer step (thrust update)", ylabel="thrust / converged thrust", title="Outer loop on the disk thrust")
    ax[1].legend(fontsize=8, loc="center right")
    save(fig, "convergence")


def tke_planes():
    fig, ax = plt.subplots(2, 1, figsize=(10, 4.8), sharex=True)
    for a_, yaw in zip(ax, (0, 30)):
        c = case(f"single_yaw{yaw}_h8")
        g = grid(c)
        k = as_grid(read_field(c, "k"), g)[0]
        ti = np.sqrt(2 * k / 3) * 100
        im = a_.pcolormesh(g["x"], g["y"], ti, cmap="magma_r", vmin=5, vmax=14, shading="auto", rasterized=True)
        t = np.radians(yaw)
        a_.plot([0.5 * np.sin(t), -0.5 * np.sin(t)], [-0.5 * np.cos(t), 0.5 * np.cos(t)], color="k", lw=3)
        a_.set(xlim=(-2, 15), ylim=(-2, 2), aspect="equal", ylabel="y / D")
        a_.set_title(f"yaw {yaw}°", fontsize=9, loc="left")
        a_.grid(False)
    ax[-1].set_xlabel("x / D")
    fig.colorbar(im, ax=ax, shrink=0.8, label="turbulence intensity √(2k/3)/U∞ [%]")
    save(fig, "tke_planes")


def ambient():
    c = case("single_yaw0_h8")
    g = grid(c)
    k = as_grid(read_field(c, "k"), g)[0]
    j = int(np.argmin(abs(g["y"] - 3.0)))
    j0 = int(np.argmin(abs(g["y"] - 0.0)))
    fig, ax = plt.subplots(figsize=(7, 3.4))
    ax.plot(g["x"], np.sqrt(2 * k[j] / 3) * 100, color="#9ca3af", lw=2, label="y = 3 D (outside the wake)")
    ax.plot(g["x"], np.sqrt(2 * k[j0] / 3) * 100, color=C_CFD, lw=2, label="y = 0 (wake axis)")
    ax.axhline(6, color=C_FL, ls="--", label="inflow value 6 %")
    ax.set(xlim=(-5, 20), ylim=(0, 16), xlabel="x / D", ylabel="TI [%] at hub height",
           title="Ambient turbulence is preserved by decay control")
    ax.legend(fontsize=8)
    save(fig, "ambient_turbulence")


def profiles_yaw():
    fl = pd.read_csv(os.path.join(FL, "single_profiles.csv"))
    fig, ax = plt.subplots(len((0, 10, 20, 30)), 4, figsize=(13, 10), sharey=True, sharex=True)
    for i, yaw in enumerate((0, 10, 20, 30)):
        c = case(f"single_yaw{yaw}_h8")
        g, U = hub_plane(c)
        for jx, xd in enumerate((3, 5, 7, 10)):
            y, u = profile(c, xd, g, U)
            ax[i, jx].plot(u, y, color=C_CFD, lw=2, label="OpenFOAM")
            q = fl[(fl.yaw == yaw) & (fl.x_D == xd)]
            ax[i, jx].plot(q.u_U, q.y_D, "--", color=C_FL, lw=1.6, label="FLORIS")
            ax[i, jx].set(xlim=(0.35, 1.05), ylim=(-2, 2))
            if i == 0:
                ax[i, jx].set_title(f"x = {xd} D")
            if jx == 0:
                ax[i, jx].set_ylabel(f"yaw {yaw}°\ny / D")
            if i == 3:
                ax[i, jx].set_xlabel("u / U∞")
    ax[0, 0].legend(fontsize=8, loc="lower left")
    save(fig, "profiles_yaw")


def power_loss():
    s = json.load(open(os.path.join(ROOT, "results", "summary.json")))["single_power_yaw"]
    yaws = np.array(sorted(int(k) for k in s))
    p = np.array([s[str(y)] for y in yaws])
    g = np.linspace(0, 32, 100)
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for e, ls in ((1.88, "--"), (2.0, ":"), (3.0, "-.")):
        ax.plot(g, np.cos(np.radians(g)) ** e, ls, color="#6b7280", lw=1.2, label=f"cos^{e:g}(γ)")
    ax.plot(yaws, p, "o", ms=9, color=C_CFD, mec="k", label="OpenFOAM, single rotor")
    ax.set(xlabel="yaw angle γ [deg]", ylabel="P(γ) / P(0)", ylim=(0.6, 1.02), title="Power of a yawed rotor")
    ax.legend(fontsize=8)
    save(fig, "power_loss")
    return {str(y): float(math.log(v) / math.log(math.cos(math.radians(y)))) for y, v in zip(yaws, p) if y > 0}


def cross_sections():
    xs = (2, 5, 8, 11)
    fig, ax = plt.subplots(2, len(xs), figsize=(13, 5.2))
    for i, yaw in enumerate((0, 30)):
        c = case(f"single_yaw{yaw}_h8")
        g = grid(c)
        V = as_grid(read_field(c, "U"), g)
        jy = abs(g["y"]) < 1.8
        kz = g["z"] < 1.2
        y, z = g["y"][jy], g["z"][kz]
        Z2 = np.concatenate([-z[::-1], z])
        for jx, xd in enumerate(xs):
            ix = int(np.argmin(abs(g["x"] - xd)))
            u = V[np.ix_(kz, jy)][:, :, ix, 0]
            uu = np.concatenate([u[::-1], u])
            im = ax[i, jx].pcolormesh(y, Z2, uu, cmap="RdYlBu_r", vmin=0.45, vmax=1.02, shading="gouraud",
                                      rasterized=True)
            ax[i, jx].add_patch(plt.Circle((0, 0), 0.5, fill=False, ls="--", color="k", lw=0.8))
            ax[i, jx].set(xlim=(-1.8, 1.8), ylim=(-1.2, 1.2), aspect="equal")
            ax[i, jx].grid(False)
            if i == 0:
                ax[i, jx].set_title(f"x = {xd} D")
            if jx == 0:
                ax[i, jx].set_ylabel(f"yaw {yaw}°\nz / D")
            if i == 1:
                ax[i, jx].set_xlabel("y / D")
    fig.colorbar(im, ax=ax, shrink=0.7, label="u / U∞")
    save(fig, "cross_sections")


def pair_inflow():
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for yaw in (0, 10, 20, 25, 30):
        c = case(f"pair_yaw{yaw}_h8")
        y, u = profile(c, 6.75)
        ax.plot(u, y, color=BLUES[yaw], lw=2, label=f"T1 yaw {yaw}°")
    ax.axhspan(-0.5, 0.5, color="#fef3c7", alpha=0.6, lw=0)
    ax.text(0.42, 0.52, "rotor of T2", fontsize=8)
    ax.set(xlim=(0.4, 1.05), ylim=(-2, 2), xlabel="u / U∞", ylabel="y / D",
           title="Hub-height inflow of T2, 0.25 D upstream of it")
    ax.legend(fontsize=8, loc="lower left")
    save(fig, "pair_inflow")


def main():
    style()
    os.makedirs(FIG, exist_ok=True)
    info = {}
    momentum_theory()
    domain()
    mesh_views()
    info["kernel"] = kernel_figure()
    convergence()
    tke_planes()
    ambient()
    profiles_yaw()
    info["power_exponent"] = power_loss()
    cross_sections()
    pair_inflow()
    json.dump(info, open(os.path.join(ROOT, "results", "report_figures.json"), "w"), indent=1)
    print(info)


if __name__ == "__main__":
    main()
