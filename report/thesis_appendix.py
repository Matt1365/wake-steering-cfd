"""Appendices: run matrix, solver dictionaries, Fluent set-up, reproducibility."""
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def build(doc, d, runs_dir):
    doc.chapter("Appendix A  Run matrix and computational cost")
    doc.p("{T:runs} lists all simulations of this work. Times are wall-clock times on one core of the cloud "
          "workstation used (two cores were available, so two cases ran in parallel).")
    rows = [["Case", "Phase", "Mesh", "Cells", "Turbines (x, y, yaw)", "Iterations", "Time [min]"]]

    def add(name, phase):
        p = os.path.join(runs_dir, name, "disk_history.json")
        if not os.path.exists(p):
            return
        m = json.load(open(p))
        h = m["history"][-1]
        tur = "; ".join(f"({t[0]:g}, {t[1]:g}, {t[2]:g}°)" for t in m["turbines"])
        rows.append([name, phase, f"D/{round(1 / m['h'])}", f"{m['cells']:,}", tur, h["iter"], f"{h['elapsed_s'] / 60:.1f}"])

    for n in ("cal_h8_L25", "cal_h8_L10", "cal_h8_L07", "cal_h8_L05", "ms_h12", "ms_h16"):
        add(n, "B1 cal.")
    for y in (0, 10, 20, 30):
        add(f"single_yaw{y}_h8", "B1")
    for y in (0, 10, 20, 25, 30):
        add(f"pair_yaw{y}_h8", "B1")
    for y in (0, 20):
        add(f"pair_yaw{y}_h12", "B1")
    for n in ("abl_empty_h8", "abl_cal_h8", "abl_cal_h12"):
        add(n, "B2 cal.")
    for y in (0, 10, 20, 30):
        add(f"abl_single_yaw{y}_h8", "B2")
    for y in (0, 10, 20, 25, 30):
        add(f"abl_pair_yaw{y}_h8", "B2")
    for y in (0, 20):
        add(f"abl_pair_yaw{y}_h12", "B2")
    doc.table(rows, "Run matrix (cal. = calibration or mesh study).", "runs",
              widths=[2200, 800, 700, 1000, 2600, 900, 870])

    doc.chapter("Appendix B  Solver settings")
    doc.p("The essential OpenFOAM dictionaries of the phase B1 cases are reproduced below; phase B2 uses the same "
          "schemes and solvers, without decay control and with the boundary conditions of Section 7.1.")
    doc.h3("fvSchemes")
    doc.code(["ddtSchemes      { default steadyState; }",
              "gradSchemes     { default Gauss linear; grad(U) cellLimited Gauss linear 1; }",
              "divSchemes",
              "{",
              "    default none;",
              "    div(phi,U)      bounded Gauss linearUpwind grad(U);",
              "    div(phi,k)      bounded Gauss upwind;",
              "    div(phi,omega)  bounded Gauss upwind;",
              "    div((nuEff*dev2(T(grad(U))))) Gauss linear;",
              "}",
              "laplacianSchemes { default Gauss linear corrected; }",
              "snGradSchemes   { default corrected; }"])
    doc.h3("fvSolution")
    doc.code(["p      { solver GAMG; smoother DICGaussSeidel; tolerance 1e-7; relTol 0.05; }",
              "U|k|omega { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; }",
              "SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }",
              "relaxationFactors { equations { U 0.85; k 0.7; omega 0.7; } fields { p 1.0; } }"])
    doc.h3("turbulenceProperties (phase B1)")
    doc.code(["RASModel kOmegaSST;",
              "kOmegaSSTCoeffs { decayControl yes; kInf 5.4e-03; omegaInf 1.917; }   // TI 6 %, l = 0.07 D"])
    doc.h3("Disk source (one of twelve weight groups per disk)")
    doc.code(["disk1_bin11",
              "{",
              "    type vectorSemiImplicitSource;",
              "    vectorSemiImplicitSourceCoeffs",
              "    {",
              "        selectionMode points;  points ((x1 y1 z1) (x2 y2 z2) ...);",
              "        volumeMode absolute;",
              "        injectionRateSuSp { U ((Fx Fy 0) 0); }",
              "    }",
              "}"])

    doc.chapter("Appendix C  Set-up for Ansys Fluent")
    fv = json.load(open(os.path.join(ROOT, "fluent", "setup_values_h8.json")))
    doc.p("The folder fluent/ of the repository contains the D/8 mesh in Fluent format (wake_h8.msh.gz, coordinates "
          "in rotor diameters), a journal (wake_setup.jou) and the values of {T:fluent}. The set-up reproduces the "
          "unyawed single-rotor case of phase B1 in dimensional form. Because Fluent was not available, it has not "
          "been run; the text-interface prompts differ between Fluent versions, and the README in the folder "
          "describes the same steps in the graphical interface:")
    doc.numbered([
        "read the mesh and scale it by 242.24 in all directions;",
        "select the k-ω SST model and set air to ρ = 1.225 kg/m³, μ = 1.7894·10⁻⁵ kg/(m s);",
        "set the inlet to a velocity inlet (8 m/s, TI 6 %, length scale 16.96 m), the outlet to a pressure outlet, "
        "the sides and the hub plane to symmetry;",
        "mark the disk with a cylindrical cell register and separate it into its own cell zone;",
        "add the momentum source to the disk zone and the ambient-turbulence sources to all fluid zones;",
        "use second-order upwind for momentum, first order for k and ω, initialise from the inlet and iterate "
        "about 1500 iterations.",
    ], instance=3)
    doc.table([["Quantity", "Value"],
               ["thrust of the half rotor", f"{fv['thrust_half_rotor_N']:.4g} N"],
               ["disk volume (52 cells)", f"{fv['disk_volume_m3']:.4g} m³"],
               ["x-momentum source", f"{fv['source_x_N_m3']:.4f} N/m³"],
               ["k∞, ω∞", f"{fv['k_inf_m2s2']:.4f} m²/s², {fv['omega_inf_1s']:.5f} 1/s"],
               ["k source (all zones)", f"{fv['S_k_ambient_W_m3']:.4g} W/m³"],
               ["ω source (all zones)", f"{fv['S_omega_ambient_kg_m3s2']:.4g} kg/(m³ s²)"]],
              "Values for the Fluent set-up (unyawed single rotor, mesh D/8).", "fluent", widths=[4300, 4770])

    doc.chapter("Appendix D  Reproducibility")
    doc.p("All scripts, the processed results, the figures and the animations are contained in the repository "
          "wake-steering-cfd. The sequence of commands is:")
    doc.code(["pip install -r requirements.txt",
              "python scripts/floris_reference.py            # FLORIS reference",
              "export WSC_RUNS=$PWD/runs                     # OpenFOAM v1912 environment sourced",
              "scripts/run_all.sh A & scripts/run_all.sh B   # phase B1: calibration, mesh study, sweeps",
              "scripts/run_b2.sh A & scripts/run_b2.sh B     # phase B2: ABL inflow",
              "python scripts/analyse.py && python scripts/analyse_b2.py",
              "python scripts/report_figures.py && python scripts/animate.py yaw sections",
              "python report/build_thesis.py && node report/render_thesis.js report/thesis.json report/thesis.docx",
              "pytest -q"])
    doc.p("The complete computation of both phases takes about four hours on a two-core machine. The tests check "
          "the mesh grading, momentum theory, the yaw independence of the force kernel and the consistency of the "
          "published results.")
