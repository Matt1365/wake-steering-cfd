"""Phase B2: neutral atmospheric boundary layer (ABL) inflow over rough ground.

Full-height domain (no symmetry plane): x in [-5, 20] D, y in [-4, 4] D, z in [0, 4] D, ground at
z = 0, hub height z_h = 150 m / 242.24 m = 0.619 D. Inflow profiles after Richards & Hoxey (1993):

    U(z) = u*/kappa ln((z + z0)/z0),   k = u*^2 / sqrt(C_mu),   omega = u* / (sqrt(C_mu) kappa (z + z0))

with U(z_h) = 1 and z0 chosen so that the turbulence intensity at hub height is 6 %, as in B1
(z0 = 5.6 mm in full scale, a smooth offshore surface). The ground is a rough wall
(nutkAtmRoughWallFunction), the top boundary keeps the inflow values.
"""
from __future__ import annotations

import math
import os
import re
import shutil

import numpy as np

from .case import _outer, _w, write_case

D_M = 242.24
Z_HUB = 150.0 / D_M
KAPPA, CMU = 0.41, 0.09
X0, X1, Y0, ZT = -5.0, 20.0, 4.0, 4.0
CORE_X, CORE_Y, CORE_Z = (-1.0, 16.0), 1.5, 1.5


def log_law(ti_hub=0.06, z_hub=Z_HUB):
    """u*, z0 (in D) such that U(z_hub) = 1 and TI(z_hub) = ti_hub."""
    lnr = math.sqrt(2 / 3) * KAPPA / (CMU ** 0.25 * ti_hub)          # ln((z_h + z0)/z0)
    z0 = z_hub / (math.exp(lnr) - 1)
    ustar = KAPPA / lnr
    return ustar, z0


def profiles(z, ustar, z0):
    U = ustar / KAPPA * np.log((z + z0) / z0)
    k = np.full_like(z, ustar ** 2 / math.sqrt(CMU))
    omega = ustar / (math.sqrt(CMU) * KAPPA * (z + z0))
    return U, k, omega


def shear_exponent(ustar, z0, z1=0.5 * Z_HUB, z2=1.5 * Z_HUB):
    U1, _, _ = profiles(np.array([z1]), ustar, z0)
    U2, _, _ = profiles(np.array([z2]), ustar, z0)
    return float(np.log(U2[0] / U1[0]) / np.log(z2 / z1))


def grading_spec(h):
    xu, xd = _outer(CORE_X[0] - X0, h), _outer(X1 - CORE_X[1], h)
    yo = _outer(Y0 - CORE_Y, h)
    zo = _outer(ZT - CORE_Z, h)
    return {
        "x": [(CORE_X[0] - X0, xu[0], 1 / xu[1]), (CORE_X[1] - CORE_X[0], round((CORE_X[1] - CORE_X[0]) / h), 1),
              (X1 - CORE_X[1], xd[0], xd[1])],
        "y": [(Y0 - CORE_Y, yo[0], 1 / yo[1]), (2 * CORE_Y, round(2 * CORE_Y / h), 1), (Y0 - CORE_Y, yo[0], yo[1])],
        "z": [(CORE_Z, round(CORE_Z / h), 1), (ZT - CORE_Z, zo[0], zo[1])],
    }


def n_cells(h):
    g = grading_spec(h)
    return math.prod(sum(s[1] for s in g[d]) for d in "xyz")


def write_blockmesh(case, h):
    g = grading_spec(h)
    n = {d: sum(s[1] for s in g[d]) for d in "xyz"}

    def grad(d):
        L = sum(s[0] for s in g[d])
        return "(" + " ".join(f"({s[0] / L:.6f} {s[1] / n[d]:.6f} {s[2]:.6f})" for s in g[d]) + ")"

    v = [(X0, -Y0, 0), (X1, -Y0, 0), (X1, Y0, 0), (X0, Y0, 0), (X0, -Y0, ZT), (X1, -Y0, ZT), (X1, Y0, ZT), (X0, Y0, ZT)]
    body = "convertToMeters 1;\nvertices\n(\n" + "".join(f"    ({a} {b} {c})\n" for a, b, c in v) + ");\n"
    body += (f"blocks\n(\n    hex (0 1 2 3 4 5 6 7) ({n['x']} {n['y']} {n['z']}) "
             f"simpleGrading ({grad('x')} {grad('y')} {grad('z')})\n);\nedges ();\n")
    body += """boundary
(
    inlet  { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    sides  { type patch; faces ((0 1 5 4) (3 7 6 2)); }
    top    { type patch; faces ((4 5 6 7)); }
    ground { type wall; faces ((0 3 2 1)); }
);
mergePatchPairs ();
"""
    _w(f"{case}/system/blockMeshDict", "dictionary", "blockMeshDict", body)
    return n


def patch_face_centres(case, patch):
    pm = os.path.join(case, "constant", "polyMesh")
    bnd = open(os.path.join(pm, "boundary")).read()
    m = re.search(patch + r"\s*\{[^}]*nFaces\s+(\d+);[^}]*startFace\s+(\d+);", bnd)
    nf, sf = int(m.group(1)), int(m.group(2))
    from .field import read_points
    P = read_points(case)
    txt = open(os.path.join(pm, "faces")).read()
    m = re.search(r"\n(\d+)\s*\(", txt)
    body = txt[m.end():]
    faces = re.findall(r"\d+\(([^)]*)\)", body)
    cen = np.array([P[[int(i) for i in faces[f].split()]].mean(axis=0) for f in range(sf, sf + nf)])
    return cen


def _nonuniform(vals, vector=False):
    if vector:
        return f"nonuniform List<vector> {len(vals)}(" + " ".join(f"({a:.7e} 0 0)" for a in vals) + ")"
    return f"nonuniform List<scalar> {len(vals)}(" + " ".join(f"{a:.7e}" for a in vals) + ")"


def write_abl_case(case, h, turbines, ti_hub=0.06, nu=1e-5):
    """Mesh dictionary and solver dictionaries (fields follow after blockMesh: write_abl_fields)."""
    write_case(case, h, [(x, y, yaw) for x, y, yaw in turbines])      # dictionaries, then replace geometry
    for d in ("0",):
        shutil.rmtree(os.path.join(case, d), ignore_errors=True)
    write_blockmesh(case, h)
    ustar, z0 = log_law(ti_hub)
    _w(f"{case}/constant/turbulenceProperties", "dictionary", "turbulenceProperties",
       "simulationType RAS;\nRAS\n{\n    RASModel kOmegaSST;\n    turbulence on;\n    printCoeffs on;\n}\n")
    return ustar, z0


def write_abl_fields(case, ustar, z0):
    zi = patch_face_centres(case, "inlet")[:, 2]
    Ui, ki, oi = profiles(zi, ustar, z0)
    Ut, kt, ot = profiles(np.array([ZT]), ustar, z0)
    sides = "    sides { type slip; }\n"
    _w(f"{case}/0/U", "volVectorField", "U",
       "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (1 0 0);\nboundaryField\n{\n"
       f"    inlet {{ type fixedValue; value {_nonuniform(Ui, True)}; }}\n"
       "    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (1 0 0); }\n"
       f"    top {{ type fixedValue; value uniform ({Ut[0]:.7e} 0 0); }}\n"
       "    ground { type noSlip; }\n" + sides + "}\n")
    _w(f"{case}/0/p", "volScalarField", "p",
       "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
       "    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n"
       "    top { type zeroGradient; }\n    ground { type zeroGradient; }\n" + sides + "}\n")
    _w(f"{case}/0/k", "volScalarField", "k",
       f"dimensions [0 2 -2 0 0 0 0];\ninternalField uniform {kt[0]:.7e};\nboundaryField\n{{\n"
       f"    inlet {{ type fixedValue; value {_nonuniform(ki)}; }}\n"
       f"    outlet {{ type inletOutlet; inletValue uniform {kt[0]:.7e}; value uniform {kt[0]:.7e}; }}\n"
       f"    top {{ type fixedValue; value uniform {kt[0]:.7e}; }}\n"
       f"    ground {{ type kqRWallFunction; value uniform {kt[0]:.7e}; }}\n" + sides + "}\n")
    om_hub = profiles(np.array([Z_HUB]), ustar, z0)[2][0]
    _w(f"{case}/0/omega", "volScalarField", "omega",
       f"dimensions [0 0 -1 0 0 0 0];\ninternalField uniform {om_hub:.7e};\nboundaryField\n{{\n"
       f"    inlet {{ type fixedValue; value {_nonuniform(oi)}; }}\n"
       f"    outlet {{ type inletOutlet; inletValue uniform {om_hub:.7e}; value uniform {om_hub:.7e}; }}\n"
       f"    top {{ type fixedValue; value uniform {ot[0]:.7e}; }}\n"
       f"    ground {{ type omegaWallFunction; value uniform {om_hub:.7e}; }}\n" + sides + "}\n")
    _w(f"{case}/0/nut", "volScalarField", "nut",
       "dimensions [0 2 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
       "    \"(inlet|outlet|top)\" { type calculated; value uniform 0; }\n"
       f"    ground {{ type nutkAtmRoughWallFunction; z0 uniform {z0:.7e}; value uniform 0; }}\n" + sides + "}\n")
