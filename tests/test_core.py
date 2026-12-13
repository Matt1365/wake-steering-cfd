import json
import math
import os

import numpy as np
import pytest

from wsc.case import CORE_X, X0, X1, grading_spec, n_cells
from wsc.disk import ct_prime, induction, kernel
from wsc.field import cell_volumes

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


@pytest.mark.parametrize("h", [1 / 8, 1 / 12, 1 / 16])
def test_grading_fills_domain_with_core_cells_of_size_h(h):
    g = grading_spec(h)
    assert abs(sum(s[0] for s in g["x"]) - (X1 - X0)) < 1e-12
    core = g["x"][1]
    assert abs(core[0] / core[1] - h) < 1e-9 and core[0] == CORE_X[1] - CORE_X[0]
    assert n_cells(h) == math.prod(sum(s[1] for s in g[d]) for d in "xyz")


def test_momentum_theory():
    a = induction(0.778)
    assert abs(4 * a * (1 - a) - 0.778) < 1e-12
    assert abs(ct_prime(0.778) - 0.778 / (1 - a) ** 2) < 1e-12
    assert 0.26 < a < 0.27


def uniform_grid(h=0.1):
    xf = np.arange(-1, 1 + 1e-9, h)
    yf = np.arange(-1, 1 + 1e-9, h)
    zf = np.arange(0, 1 + 1e-9, h)
    c = lambda f: 0.5 * (f[1:] + f[:-1])  # noqa: E731
    return {"x": c(xf), "y": c(yf), "z": c(zf), "dx": np.diff(xf), "dy": np.diff(yf), "dz": np.diff(zf),
            "shape": (len(zf) - 1, len(yf) - 1, len(xf) - 1)}


def test_force_kernel_is_independent_of_yaw():
    g = uniform_grid(0.05)
    V = cell_volumes(g)
    sums = []
    for yaw in (0, 10, 20, 25, 30):
        cells, w = kernel(g, 0.0, 0.0, yaw, 0.05)
        sums.append(float((w * V[cells]).sum()))
    # integral of the kernel = half-disk area x sqrt(pi) sigma, independent of the yaw angle
    expected = math.pi / 8 * math.sqrt(math.pi) * 0.05
    assert max(sums) / min(sums) - 1 < 0.01
    assert abs(np.mean(sums) / expected - 1) < 0.03


def test_published_results_are_consistent():
    s = json.load(open(os.path.join(ROOT, "results", "summary.json")))
    p = s["pair"]
    assert p["best_gain_openfoam"] > 0 and p["best_gain_floris"] > 0
    assert 15 <= p["best_yaw_floris"] <= 30
    powers = s["single_power_yaw"]
    assert powers["0"] == 1.0 and powers["10"] > powers["20"] > powers["30"]


def test_abl_log_law_gives_target_hub_values():
    from wsc import abl
    ustar, z0 = abl.log_law(0.06)
    U, k, _ = abl.profiles(np.array([abl.Z_HUB]), ustar, z0)
    assert abs(U[0] - 1) < 1e-12
    assert abs(math.sqrt(2 * k[0] / 3) / U[0] - 0.06) < 1e-12
    assert 0.08 < abl.shear_exponent(ustar, z0) < 0.12


def test_abl_inflow_is_horizontally_homogeneous():
    s = json.load(open(os.path.join(ROOT, "results", "b2", "summary_b2.json")))
    for r in s["empty_domain"]:
        assert abs(r["U_hub"] - 1) < 2e-3
        assert abs(r["TI_hub_percent"] - 6) < 0.1
    exps = [r["p_exponent"] for r in s["single"] if r["yaw"] > 0]
    assert all(1.6 < e < 2.2 for e in exps)
