"""Read the structured single-block mesh and ascii volume fields written by OpenFOAM."""
from __future__ import annotations

import os
import re

import numpy as np


def _ascii_list(text, ncomp):
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", text)
    if m:
        n = int(m.group(1))
        body = text[m.end():]
        if ncomp == 1:
            vals = np.fromstring(body, sep=" ", count=n)
        else:
            vals = np.fromstring(body.replace("(", " ").replace(")", " "), sep=" ", count=n * ncomp)
            vals = vals.reshape(n, ncomp)
        return vals
    m = re.search(r"internalField\s+uniform\s+(\(([^)]*)\)|\S+);", text)
    if m:
        return np.array([float(v) for v in m.group(2).split()]) if m.group(2) else float(m.group(1))
    raise ValueError("internalField not found")


def read_field(case, name, time=None):
    time = time or latest_time(case)
    with open(os.path.join(case, time, name)) as f:
        text = f.read()
    return _ascii_list(text, 3 if name == "U" else 1)


def latest_time(case):
    times = []
    for d in os.listdir(case):
        try:
            times.append((float(d), d))
        except ValueError:
            pass
    return max(times)[1]


def read_points(case):
    with open(os.path.join(case, "constant", "polyMesh", "points")) as f:
        text = f.read()
    m = re.search(r"\n(\d+)\s*\(", text)
    n = int(m.group(1))
    return np.fromstring(text[m.end():].replace("(", " ").replace(")", " "), sep=" ", count=3 * n).reshape(n, 3)


def block_shape(case):
    with open(os.path.join(case, "system", "blockMeshDict")) as f:
        m = re.search(r"hex \(0 1 2 3 4 5 6 7\) \((\d+) (\d+) (\d+)\)", f.read())
    return tuple(int(v) for v in m.groups())


def grid(case):
    """Cell centres (nz, ny, nx, 3) and cell sizes for the single hex block (i fastest)."""
    nx, ny, nz = block_shape(case)
    P = read_points(case).reshape(nz + 1, ny + 1, nx + 1, 3)
    xs, ys, zs = P[0, 0, :, 0], P[0, :, 0, 1], P[:, 0, 0, 2]
    xc, yc, zc = 0.5 * (xs[1:] + xs[:-1]), 0.5 * (ys[1:] + ys[:-1]), 0.5 * (zs[1:] + zs[:-1])
    return {"x": xc, "y": yc, "z": zc, "dx": np.diff(xs), "dy": np.diff(ys), "dz": np.diff(zs),
            "shape": (nz, ny, nx), "xf": xs, "yf": ys, "zf": zs}


def read_cellset(case, name):
    with open(os.path.join(case, "constant", "polyMesh", "sets", name)) as f:
        text = f.read()
    m = re.search(r"\n(\d+)\s*\(", text)
    if m is None:                                    # short lists are written on one line: n(a b c)
        m = re.search(r"\n(\d+)\(", text)
    n = int(m.group(1))
    return np.fromstring(text[m.end():].replace(")", " "), sep=" ", count=n).astype(int)


def as_grid(values, g):
    nz, ny, nx = g["shape"]
    return values.reshape(nz, ny, nx, -1) if values.ndim == 2 else values.reshape(nz, ny, nx)


def cell_volumes(g):
    dz, dy, dx = np.meshgrid(g["dz"], g["dy"], g["dx"], indexing="ij")
    return (dx * dy * dz).ravel()
