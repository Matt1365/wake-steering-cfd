"""Actuator-disk thrust update (Ct' formulation, disk-averaged normal velocity).

The thrust of each disk is set from the velocity at the disk itself,
    T = 1/2 * Ct' * A * <U . n>^2,       P = 1/2 * Cp' * A * <U . n>^3,
with Ct' = Ct / (1 - a)^2 and Cp' = Cp / (1 - a)^3 from one-dimensional momentum theory. Because
<U . n> is measured at the disk, the same Ct' applies to a turbine in a wake or a yawed turbine
(normal velocity only), as in large-eddy simulations of wind farms. Only the upper half of the
rotor is in the domain, so A = pi/8 (D = 1). The force on the fluid is -T n.

The force is spread over the cells with a smooth kernel (Gaussian across the disk, tanh edge at the
rotor radius) rather than a stair-stepped cylinder of cells, so that a yawed disk is represented as
consistently as an aligned one. The same kernel weights the disk-averaged velocity.
"""
from __future__ import annotations

import math

import numpy as np

from .field import cell_volumes, read_cellset, read_field

A_HALF = math.pi / 8


def induction(ct):
    return 0.5 * (1 - math.sqrt(1 - ct))


def ct_prime(ct):
    a = induction(ct)
    return ct / (1 - a) ** 2


def normal(yaw_deg):
    return np.array([math.cos(math.radians(yaw_deg)), math.sin(math.radians(yaw_deg)), 0.0])


def kernel(g, x0, y0, yaw_deg, h, sigma_h=1.0, edge_h=0.5, cutoff=1e-3, zc=0.0):
    """Cell indices and weights w = exp(-(s/sigma)^2) * 0.5 (1 - tanh((r - R)/delta)), R = 0.5."""
    nz, ny, nx = g["shape"]
    Z, Y, X = np.meshgrid(g["z"], g["y"], g["x"], indexing="ij")
    n = normal(yaw_deg)
    dx, dy = X - x0, Y - y0
    s = dx * n[0] + dy * n[1]
    r = np.sqrt((dx * -n[1] + dy * n[0]) ** 2 + (Z - zc) ** 2)
    w = np.exp(-(s / (sigma_h * h)) ** 2) * 0.5 * (1 - np.tanh((r - 0.5) / (edge_h * h)))
    w = w.ravel()
    cells = np.where(w > cutoff)[0]
    return cells, w[cells]


def disk_velocity(case, g, x0, y0, yaw_deg, h, time=None, zc=0.0):
    cells, w = kernel(g, x0, y0, yaw_deg, h, zc=zc)
    U = read_field(case, "U", time)
    if np.ndim(U) == 1:                                     # uniform initial field
        return float(U @ normal(yaw_deg))
    wv = w * cell_volumes(g)[cells]
    un = U[cells] @ normal(yaw_deg)
    return float(np.sum(un * wv) / np.sum(wv))


A_FULL = math.pi / 4


def thrust(ctp, ud, area=A_HALF):
    return 0.5 * ctp * area * ud ** 2


def force_on_fluid(T, yaw_deg):
    n = normal(yaw_deg)
    return (-T * n[0], -T * n[1])
