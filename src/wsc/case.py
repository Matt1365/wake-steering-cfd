"""OpenFOAM case set-up for actuator-disk wake simulations (non-dimensional: D = 1, U_inf = 1).

Domain (rotor centre at the origin, flow in +x):
    x in [-5, 20] D, y in [-4, 4] D, z in [0, 3] D with a symmetry plane at z = 0 (hub height).
Without shear the flow is symmetric about the horizontal plane through the hub, also for a yawed
rotor (yaw is a rotation about z), so only the upper half is computed.

A uniform core block of cell size h covers -1 < x < 16, |y| < 1.5, 0 < z < 1; outside it the
cells grow geometrically towards the boundaries.
"""
from __future__ import annotations

import math
import os
import shutil
import subprocess

X0, X1, Y0, Z1 = -5.0, 20.0, 4.0, 3.0
CORE_X = (-1.0, 16.0)
CORE_Y = 1.5
CORE_Z = 1.0
GROWTH = 1.15


def _hdr(cls, obj, loc="system"):
    return ("FoamFile\n{\n    version 2.0;\n    format ascii;\n    class " + cls + ";\n    location \"" + loc
            + "\";\n    object " + obj + ";\n}\n")


def _w(path, cls, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(_hdr(cls, obj, os.path.basename(os.path.dirname(path))) + body)


def _outer(length, h, growth=GROWTH):
    """Cells and expansion ratio (last/first) for a segment that starts with cell size h."""
    n = max(2, math.ceil(math.log(1 + length * (growth - 1) / h) / math.log(growth)))
    # the expansion ratio that fits exactly n cells, first cell h
    lo, hi = 1.0, 1e4
    for _ in range(200):
        r = 0.5 * (lo + hi)
        g = r ** (1 / (n - 1))
        s = h * (g ** n - 1) / (g - 1) if g > 1 else h * n
        lo, hi = (r, hi) if s < length else (lo, r)
    return n, r


def grading_spec(h):
    """Per-direction list of (length, cells, expansion) segments."""
    xu = _outer(CORE_X[0] - X0, h)
    xd = _outer(X1 - CORE_X[1], h)
    nx_core = round((CORE_X[1] - CORE_X[0]) / h)
    yo = _outer(Y0 - CORE_Y, h)
    ny_core = round(2 * CORE_Y / h)
    zo = _outer(Z1 - CORE_Z, h)
    nz_core = round(CORE_Z / h)
    return {
        "x": [(CORE_X[0] - X0, xu[0], 1 / xu[1]), (CORE_X[1] - CORE_X[0], nx_core, 1), (X1 - CORE_X[1], xd[0], xd[1])],
        "y": [(Y0 - CORE_Y, yo[0], 1 / yo[1]), (2 * CORE_Y, ny_core, 1), (Y0 - CORE_Y, yo[0], yo[1])],
        "z": [(CORE_Z, nz_core, 1), (Z1 - CORE_Z, zo[0], zo[1])],
    }


def n_cells(h):
    g = grading_spec(h)
    return math.prod(sum(s[1] for s in g[d]) for d in "xyz")


def write_blockmesh(case, h):
    g = grading_spec(h)
    n = {d: sum(s[1] for s in g[d]) for d in "xyz"}

    def grad(d):
        L = sum(s[0] for s in g[d])
        N = n[d]
        return "(" + " ".join(f"({s[0] / L:.6f} {s[1] / N:.6f} {s[2]:.6f})" for s in g[d]) + ")"

    v = [(X0, -Y0, 0), (X1, -Y0, 0), (X1, Y0, 0), (X0, Y0, 0), (X0, -Y0, Z1), (X1, -Y0, Z1), (X1, Y0, Z1), (X0, Y0, Z1)]
    body = "convertToMeters 1;\nvertices\n(\n" + "".join(f"    ({a} {b} {c})\n" for a, b, c in v) + ");\n"
    body += (f"blocks\n(\n    hex (0 1 2 3 4 5 6 7) ({n['x']} {n['y']} {n['z']}) "
             f"simpleGrading ({grad('x')} {grad('y')} {grad('z')})\n);\nedges ();\n")
    body += """boundary
(
    inlet  { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    sides  { type patch; faces ((0 1 5 4) (3 7 6 2) (4 5 6 7)); }
    hubPlane { type symmetryPlane; faces ((0 3 2 1)); }
);
mergePatchPairs ();
"""
    _w(f"{case}/system/blockMeshDict", "dictionary", "blockMeshDict", body)
    return n


def disk_sets(case, turbines, thickness):
    """topoSet: one cylinder cellSet per turbine (x, y, yaw_deg)."""
    actions = []
    for i, (x, y, yaw) in enumerate(turbines):
        nx, ny = math.cos(math.radians(yaw)), math.sin(math.radians(yaw))
        p1 = (x - 0.5 * thickness * nx, y - 0.5 * thickness * ny, 0.0)
        p2 = (x + 0.5 * thickness * nx, y + 0.5 * thickness * ny, 0.0)
        actions.append(f"""    {{
        name disk{i + 1};
        type cellSet;
        action new;
        source cylinderToCell;
        sourceInfo {{ p1 ({p1[0]:.6f} {p1[1]:.6f} {p1[2]:.6f}); p2 ({p2[0]:.6f} {p2[1]:.6f} {p2[2]:.6f}); radius 0.5; }}
    }}
""")
    _w(f"{case}/system/topoSetDict", "dictionary", "topoSetDict", "actions\n(\n" + "".join(actions) + ");\n")


def write_fvoptions_kernel(case, g, turbines, thrusts, h, n_bins=12, zc=0.0):
    """Distribute each disk force over its kernel cells in n_bins groups of similar weight.

    Each group is one vectorSemiImplicitSource with selectionMode points (one point per cell centre)
    and the group's share of the force, so the force density follows the smooth kernel."""
    import numpy as np
    from .disk import kernel, normal
    from .field import cell_volumes
    V = cell_volumes(g)
    nz, ny, nx = g["shape"]
    body = ""
    for t, ((x0, y0, yaw), T) in enumerate(zip(turbines, thrusts)):
        cells, w = kernel(g, x0, y0, yaw, h, zc=zc)
        wv = w * V[cells]
        n = normal(yaw)
        edges = np.linspace(0, w.max() * (1 + 1e-9), n_bins + 1)
        b = np.digitize(w, edges) - 1
        for k in range(n_bins):
            m = b == k
            if not m.any():
                continue
            share = T * wv[m].sum() / wv.sum()
            idx = cells[m]
            kk, rem = np.divmod(idx, nx * ny)
            jj, ii = np.divmod(rem, nx)
            pts = " ".join(f"({g['x'][i]:.6f} {g['y'][j]:.6f} {g['z'][q]:.6f})" for i, j, q in zip(ii, jj, kk))
            body += f"""disk{t + 1}_bin{k}
{{
    type            vectorSemiImplicitSource;
    active          true;
    vectorSemiImplicitSourceCoeffs
    {{
        selectionMode   points;
        points          ({pts});
        volumeMode      absolute;
        injectionRateSuSp
        {{
            U           (({-share * n[0]:.8e} {-share * n[1]:.8e} 0) 0);
        }}
    }}
}}
"""
    _w(f"{case}/constant/fvOptions", "dictionary", "fvOptions", body)


def write_fvoptions(case, forces):
    """forces: list of (Fx, Fy) total kinematic force on the fluid of each disk (half disk, z > 0)."""
    body = ""
    for i, (fx, fy) in enumerate(forces):
        body += f"""disk{i + 1}
{{
    type            vectorSemiImplicitSource;
    active          true;
    vectorSemiImplicitSourceCoeffs
    {{
        selectionMode   cellSet;
        cellSet         disk{i + 1};
        volumeMode      absolute;
        injectionRateSuSp
        {{
            U           (({fx:.8e} {fy:.8e} 0) 0);
        }}
    }}
}}
"""
    _w(f"{case}/constant/fvOptions", "dictionary", "fvOptions", body)


def ambient_turbulence(ti, length):
    k = 1.5 * ti ** 2
    omega = math.sqrt(k) / (0.09 ** 0.25 * length)
    return k, omega


def write_case(case, h, turbines, ti=0.06, length=0.25, nu=1e-5, thickness=None, end_time=400, write_interval=400):
    """Create mesh, disk cell sets, fields and dictionaries. turbines: [(x, y, yaw_deg), ...]."""
    if os.path.exists(case):
        shutil.rmtree(case)
    thickness = thickness or max(2 * h, 0.1)
    n = write_blockmesh(case, h)
    k, omega = ambient_turbulence(ti, length)
    _w(f"{case}/constant/transportProperties", "dictionary", "transportProperties",
       f"transportModel Newtonian;\nnu {nu:.6e};\n")
    _w(f"{case}/constant/turbulenceProperties", "dictionary", "turbulenceProperties",
       "simulationType RAS;\nRAS\n{\n    RASModel kOmegaSST;\n    turbulence on;\n    printCoeffs on;\n"
       f"    kOmegaSSTCoeffs {{ decayControl yes; kInf {k:.6e}; omegaInf {omega:.6e}; }}\n}}\n")
    sides = "    sides { type slip; }\n    hubPlane { type symmetryPlane; }\n"
    _w(f"{case}/0/U", "volVectorField", "U",
       "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (1 0 0);\nboundaryField\n{\n"
       "    inlet { type fixedValue; value uniform (1 0 0); }\n"
       "    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (1 0 0); }\n" + sides + "}\n")
    _w(f"{case}/0/p", "volScalarField", "p",
       "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
       "    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n"
       "    sides { type slip; }\n    hubPlane { type symmetryPlane; }\n}\n")
    for name, dims, val in (("k", "[0 2 -2 0 0 0 0]", k), ("omega", "[0 0 -1 0 0 0 0]", omega)):
        _w(f"{case}/0/{name}", "volScalarField", name,
           f"dimensions {dims};\ninternalField uniform {val:.6e};\nboundaryField\n{{\n"
           f"    inlet {{ type fixedValue; value uniform {val:.6e}; }}\n"
           f"    outlet {{ type inletOutlet; inletValue uniform {val:.6e}; value uniform {val:.6e}; }}\n"
           "    sides { type slip; }\n    hubPlane { type symmetryPlane; }\n}\n")
    _w(f"{case}/0/nut", "volScalarField", "nut",
       "dimensions [0 2 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
       "    \"(inlet|outlet)\" { type calculated; value uniform 0; }\n"
       "    sides { type slip; }\n    hubPlane { type symmetryPlane; }\n}\n")
    _w(f"{case}/system/controlDict", "dictionary", "controlDict", f"""application simpleFoam;
startFrom latestTime;
startTime 0;
stopAt endTime;
endTime {end_time};
deltaT 1;
writeControl timeStep;
writeInterval {write_interval};
purgeWrite 2;
writeFormat ascii;
writePrecision 8;
runTimeModifiable true;
""")
    _w(f"{case}/system/fvSchemes", "dictionary", "fvSchemes", """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
""")
    _w(f"{case}/system/fvSolution", "dictionary", "fvSolution", """solvers
{
    p { solver GAMG; smoother DICGaussSeidel; tolerance 1e-7; relTol 0.05; agglomerator faceAreaPair; mergeLevels 1; nCellsInCoarsestLevel 200; cacheAgglomeration true; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; nSweeps 1; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 0;
    consistent yes;
}
relaxationFactors
{
    equations { U 0.85; "(k|omega)" 0.7; }
    fields { p 1.0; }
}
""")
    _w(f"{case}/system/decomposeParDict", "dictionary", "decomposeParDict",
       "numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n")
    disk_sets(case, turbines, thickness)
    write_fvoptions(case, [(0.0, 0.0)] * len(turbines))
    return n


def run(case, cmd, log):
    env_cmd = f"source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1; cd {case} && {cmd} > {log} 2>&1"
    subprocess.run(["bash", "-c", env_cmd], check=True)
