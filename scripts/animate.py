"""Animations of the wake-steering results.

    python scripts/animate.py yaw         # hub-height wake of the turbine pair while T1 is yawed 0-30 deg
    python scripts/animate.py sections    # flight down the wake: cross-sections of the yawed and unyawed wake

The cross-section animation shows computed data only (one frame per grid plane). In the yaw
animation, frames between the computed yaw angles are linear blends of the two neighbouring
converged solutions (a visual interpolation, not a new simulation).
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from wsc.field import as_grid, grid, read_field  # noqa: E402

RUNS = os.environ.get("WSC_RUNS", os.path.join(ROOT, "runs"))
OUT = os.path.join(ROOT, "results", "animations")
C_CFD, C_FL = "#2563eb", "#ea580c"


def style():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": False, "savefig.bbox": "tight"})


def save(anim, name, fps):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, name)
    anim.save(p, writer=PillowWriter(fps=fps))
    print("wrote", p, f"{os.path.getsize(p) / 1e6:.1f} MB")


def disk_line(ax, x0, yaw, **kw):
    t = np.radians(yaw)
    ax.plot([x0 + 0.5 * np.sin(t), x0 - 0.5 * np.sin(t)], [-0.5 * np.cos(t), 0.5 * np.cos(t)], **kw)


def anim_yaw():
    yaws = [0, 10, 20, 25, 30]
    g = grid(os.path.join(RUNS, "pair_yaw0_h8"))
    U = [as_grid(read_field(os.path.join(RUNS, f"pair_yaw{y}_h8"), "U"), g)[0, :, :, 0] for y in yaws]
    cfd = pd.read_csv(os.path.join(ROOT, "results", "openfoam", "pair_power.csv"))
    fl = pd.read_csv(os.path.join(ROOT, "results", "floris", "pair_power.csv"))
    seq = []
    for k in range(len(yaws) - 1):
        for t in np.linspace(0, 1, 8, endpoint=False):
            seq.append((k, t))
    seq += [(len(yaws) - 2, 1.0)] * 12
    seq = [(0, 0.0)] * 8 + seq
    fig = plt.figure(figsize=(11, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.5, 1], wspace=0.25)
    ax, ax2 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    sel = (g["x"] > -2) & (g["x"] < 16)
    jy = (g["y"] > -2) & (g["y"] < 2)

    def draw(f):
        k, t = seq[f]
        yaw = yaws[k] + t * (yaws[k + 1] - yaws[k])
        u = (1 - t) * U[k] + t * U[k + 1]
        ax.clear()
        ax2.clear()
        ax.pcolormesh(g["x"][sel], g["y"][jy], u[np.ix_(jy, sel)], cmap="RdYlBu_r", vmin=0.35, vmax=1.05,
                      shading="auto", rasterized=True)
        disk_line(ax, 0.0, yaw, color="k", lw=3.5, solid_capstyle="round")
        disk_line(ax, 7.0, 0.0, color="k", lw=3.5, solid_capstyle="round")
        ax.annotate("", xy=(-0.9, 1.55), xytext=(-1.9, 1.55), arrowprops=dict(arrowstyle="-|>", color="k", lw=1.5))
        ax.text(-1.9, 1.15, "8 m/s\nTI 6 %", fontsize=8)
        ax.text(0.1, -1.85, "T1", fontsize=10, weight="bold")
        ax.text(7.1, -1.85, "T2", fontsize=10, weight="bold")
        ax.set(xlim=(-2, 16), ylim=(-2, 2), aspect="equal", xlabel="x / D", ylabel="y / D")
        ax.set_title(f"IEA 15 MW pair, 7 D apart: T1 yaw γ = {yaw:4.1f}°  (hub-height velocity u/U∞, OpenFOAM RANS)",
                     fontsize=10)
        ax2.plot(fl.yaw, fl.gain_percent, "--", color=C_FL, lw=1.8, label="FLORIS")
        ax2.plot(cfd.yaw, cfd.gain_percent, "o-", color=C_CFD, lw=2, label="OpenFOAM")
        gnow = np.interp(yaw, cfd.yaw, cfd.gain_percent)
        ax2.plot([yaw], [gnow], "o", ms=12, color=C_CFD, mec="k", zorder=5)
        ax2.axhline(0, color="#9ca3af", lw=0.8)
        ax2.set(xlim=(-1, 31), ylim=(-1, 8), xlabel="T1 yaw angle γ [deg]", ylabel="total power change [%]",
                title=f"farm power {gnow:+.1f} %")
        ax2.grid(alpha=0.25)
        ax2.legend(fontsize=8, loc="upper left")
    save(FuncAnimation(fig, draw, frames=len(seq)), "yaw_sweep.gif", fps=8)


def anim_sections():
    cases = [("single_yaw0_h8", "yaw 0°"), ("single_yaw30_h8", "yaw 30°")]
    g = grid(os.path.join(RUNS, cases[0][0]))
    data = [as_grid(read_field(os.path.join(RUNS, c), "U"), g) for c, _ in cases]   # (nz, ny, nx, 3)
    ix = np.where((g["x"] > -0.5) & (g["x"] < 14))[0]
    jy = np.where(abs(g["y"]) < 1.8)[0]
    kz = np.where(g["z"] < 1.2)[0]
    y, z = g["y"][jy], g["z"][kz]
    Y = np.concatenate([y, y])
    Z2 = np.concatenate([-z[::-1], z])
    seq = list(ix[::2]) + [ix[-1]] * 8
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 4.0), dpi=80)
    fig.subplots_adjust(top=0.8, wspace=0.12)

    def mirror(a, sign=1):
        return np.concatenate([sign * a[::-1], a], axis=0)

    def draw(f):
        i = seq[f]
        for a, (c, lab), V in zip(ax, cases, data):
            a.clear()
            u = V[np.ix_(kz, jy)][:, :, i, 0]
            v = V[np.ix_(kz, jy)][:, :, i, 1]
            w = V[np.ix_(kz, jy)][:, :, i, 2]
            uu, vv, ww = mirror(u), mirror(v), mirror(w, -1)
            a.pcolormesh(y, Z2, uu, cmap="RdYlBu_r", vmin=0.45, vmax=1.02, shading="gouraud", rasterized=True)
            s = 2
            a.quiver(y[::s], Z2[::s], vv[::s, ::s], ww[::s, ::s], color="k", scale=0.9, width=0.003)
            circ = plt.Circle((0, 0), 0.5, fill=False, ls="--", color="w", lw=1)
            a.add_patch(circ)
            a.set(xlim=(-1.8, 1.8), ylim=(-1.2, 1.2), aspect="equal", xlabel="y / D (looking downstream)")
            a.set_title(lab, fontsize=10)
        ax[0].set_ylabel("z / D (hub at 0)")
        fig.suptitle(f"Wake cross-section at x = {g['x'][i]:.2f} D behind the rotor: u/U∞ (colour) and "
                     "in-plane velocity (arrows)\nThe side force of the yawed rotor drives a lateral flow that "
                     "pushes the whole wake sideways", fontsize=10)
    save(FuncAnimation(fig, draw, frames=len(seq)), "wake_cross_sections.gif", fps=10)


def anim_sections_abl():
    from wsc import abl
    cases = [("abl_single_yaw0_h8", "yaw 0°"), ("abl_single_yaw30_h8", "yaw 30°")]
    g = grid(os.path.join(RUNS, cases[0][0]))
    E = as_grid(read_field(os.path.join(RUNS, "abl_empty_h8"), "U"), g)
    data = [as_grid(read_field(os.path.join(RUNS, c), "U"), g) for c, _ in cases]
    ix = np.where((g["x"] > -0.5) & (g["x"] < 14))[0]
    jy = np.where(abs(g["y"]) < 1.8)[0]
    kz = np.where(g["z"] < 1.6)[0]
    y, z = g["y"][jy], g["z"][kz]
    seq = list(ix[::2]) + [ix[-1]] * 8
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.3), dpi=80)
    fig.subplots_adjust(top=0.78, bottom=0.14, wspace=0.12)

    def draw(f):
        i = seq[f]
        for a, (c, lab), V in zip(ax, cases, data):
            a.clear()
            sub = V[np.ix_(kz, jy)][:, :, i]
            dfc = E[np.ix_(kz, jy)][:, :, i, 0] - sub[..., 0]
            a.pcolormesh(y, z, dfc, cmap="viridis", vmin=0, vmax=0.45, shading="gouraud", rasterized=True)
            s_ = 2
            a.quiver(y[::s_], z[::s_], sub[::s_, ::s_, 1], sub[::s_, ::s_, 2], color="w", scale=0.9, width=0.003)
            a.add_patch(plt.Circle((0, abl.Z_HUB), 0.5, fill=False, ls="--", color="w", lw=1))
            a.axhline(0, color="#78350f", lw=3)
            a.set(xlim=(-1.8, 1.8), ylim=(0, 1.6), aspect="equal", xlabel="y / D (looking downstream)")
            a.set_title(lab, fontsize=10)
        ax[0].set_ylabel("z / D (ground at 0)")
        fig.suptitle(f"Atmospheric boundary layer: wake cross-section at x = {g['x'][i]:.2f} D, velocity deficit "
                     "(colour) and in-plane velocity (arrows)\nThe yawed wake is pushed sideways; shear and ground break the up-down symmetry",
                     fontsize=10)
    save(FuncAnimation(fig, draw, frames=len(seq)), "wake_cross_sections_abl.gif", fps=10)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("which", nargs="+", choices=["yaw", "sections", "sections_abl"])
    a = ap.parse_args()
    style()
    for w in a.which:
        {"yaw": anim_yaw, "sections": anim_sections, "sections_abl": anim_sections_abl}[w]()


if __name__ == "__main__":
    main()
