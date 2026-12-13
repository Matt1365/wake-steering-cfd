"""Hub-height plane, centre line and lateral profiles from a converged case."""
from __future__ import annotations

import numpy as np

from .field import as_grid, grid, read_field


def hub_plane(case, field="U", time=None):
    """Values in the first cell layer above the symmetry plane z = 0 (hub height), shape (ny, nx[, 3])."""
    g = grid(case)
    v = as_grid(read_field(case, field, time), g)
    return g, v[0]


def centreline(case):
    g, U = hub_plane(case)
    j = np.argsort(abs(g["y"]))[:2]                 # the two cells either side of y = 0
    return g["x"], U[j, :, 0].mean(axis=0)


def profile(case, x_d, g=None, U=None):
    if g is None:
        g, U = hub_plane(case)
    i = int(np.argmin(abs(g["x"] - x_d)))
    w = (x_d - g["x"][i]) / (g["x"][i + 1] - g["x"][i]) if g["x"][i] <= x_d else (x_d - g["x"][i - 1]) / (g["x"][i] - g["x"][i - 1])
    i0 = i if g["x"][i] <= x_d else i - 1
    u = (1 - w) * U[:, i0, 0] + w * U[:, i0 + 1, 0]
    return g["y"], u


def wake_centre(y, u):
    d = np.clip(1 - u, 0, None)
    return float(np.sum(y * d) / np.sum(d)) if d.sum() > 0 else 0.0


def rotor_average(case, x_d, y_c=0.0, g=None, U=None):
    """Velocity averaged over a (half) rotor disk at x_d, centred at y_c, on the full 3D field."""
    gg = grid(case)
    V = as_grid(read_field(case, "U"), gg)
    i = int(np.argmin(abs(gg["x"] - x_d)))
    Z, Y = np.meshgrid(gg["z"], gg["y"], indexing="ij")
    m = (Y - y_c) ** 2 + Z ** 2 <= 0.25
    w = np.outer(gg["dz"], gg["dy"])[m]
    return float(np.sum(V[:, :, i, 0][m] * w) / np.sum(w))
