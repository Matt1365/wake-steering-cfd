"""Chapters 5-6: verification and calibration, results for uniform inflow (phase B1)."""
import math

import numpy as np


def build(doc, d):
    s, fl = d["summary"], d["floris"]
    ofp, flp, m, cal = d["of_pair"], d["fl_pair"], d["mesh"], d["cal"]
    pe = d["figs"]["power_exponent"]
    dfl = s["deflection_7D"]
    pm = s.get("pair_mesh_check", {})

    # ================================================================== 5
    doc.chapter("5  Verification and calibration")
    doc.h2("5.1  Iterative convergence")
    doc.p("{F:conv} shows the convergence of the most demanding case, the pair with the upstream turbine yawed by "
          "25°. Within the first solver step of 500 iterations the initial residuals of velocity and turbulent "
          "kinetic energy drop by eight orders of magnitude and level off at 10⁻⁸–10⁻⁹. Each thrust update "
          "perturbs the solution, but the perturbation shrinks from step to step as the thrust converges: the "
          "relative change of the thrust between updates falls from 23 % (the initial guess for the waked turbine "
          "was deliberately poor) to 1.3 %, 0.1 % and finally 0.01 %, after which the iteration stops. All cases "
          "of phase B1 converged in four outer steps, i.e. 950 solver iterations. On mesh D/8 a single-turbine "
          "case took about 5.5 minutes and a pair about 6.5 minutes on one processor core.")
    doc.fig("report_convergence.png", "Convergence of the pair at 25° yaw: solver residuals with the thrust "
            "updates marked (left) and convergence of the two thrusts and their relative change in the outer "
            "loop (right).", "conv")
    doc.h2("5.2  Ambient turbulence")
    doc.p("Without a source term the ambient turbulence would decay between the inlet and the rotor (Section 3.4). "
          "{F:amb} shows the turbulence intensity at hub height along x: outside the wake (y = 3 D) it stays at the "
          "inflow value of 6.0 % over the whole domain, which confirms that the decay control works as intended. "
          "On the wake axis the turbulence rises to 7.7 % at x ≈ 6 D as the shear layers of the wake merge, and "
          "decays slowly afterwards. {F:tke} shows the added turbulence in the hub plane: two bands of high "
          "turbulence intensity, up to 13 %, follow the shear layers at the edges of the wake and merge after "
          "about five diameters. Behind the yawed rotor the band on the side towards which the wake is deflected "
          "is stronger, because the velocity difference across the shear layer is larger there.")
    doc.fig("report_ambient_turbulence.png", "Turbulence intensity at hub height outside the wake and on the wake "
            "axis of the single unyawed rotor (mesh D/8).", "amb", width=430)
    doc.fig("report_tke_planes.png", "Turbulence intensity in the hub plane behind the single rotor at 0° and 30° "
            "yaw.", "tke")
    doc.h2("5.3  Mesh study")
    doc.p("The single unyawed turbine was computed on the three meshes of {T:meshes}, each with its own calibrated "
          "C_T′ (Section 4.5). {F:mesh} and {T:meshres} show the results. The centre-line velocity in the near wake "
          "depends on the resolution of the disk: on the coarse mesh the force is spread over a thicker region, and "
          f"the centre-line velocity at x = 3 D is 0.536 U∞ on D/8 against 0.517 U∞ on D/16. From x ≈ 5 D on, the three "
          "solutions are almost identical. The quantity that matters for the power of a downstream turbine, the "
          f"rotor-averaged velocity at 7 D, is {m.rotor_avg_7D[0]:.4f}, {m.rotor_avg_7D[1]:.4f} and "
          f"{m.rotor_avg_7D[2]:.4f} U∞ on the three meshes, a total change of "
          f"{100 * (m.rotor_avg_7D[2] / m.rotor_avg_7D[0] - 1):.1f} %. The lateral profiles at 3, 7 and 10 D lie "
          "on top of each other except at the very centre of the near wake.")
    doc.p("A formal estimate of the discretisation error with Richardson extrapolation {R:roache1994} requires "
          "monotonic convergence. For the rotor-averaged velocity at 7 D the differences between successive meshes "
          f"are {m.rotor_avg_7D[1] - m.rotor_avg_7D[0]:+.4f} and {m.rotor_avg_7D[2] - m.rotor_avg_7D[1]:+.4f}; "
          "the convergence is monotonic but not in the asymptotic range, because the kernel width changes with "
          "the mesh (σ = h) and the disk representation therefore changes together with the discretisation. The "
          "spread of 0.8 % between the coarsest and the finest mesh is therefore used as the uncertainty estimate. "
          "For the power of the waked turbine, which scales with the cube of its inflow velocity, this corresponds "
          "to about 2.5 %.")
    rows = [["Quantity", "D/8", "D/12", "D/16"]]
    rows.append(["calibrated C_T′"] + [f"{v:.3f}" for v in m.ctp_effective])
    rows.append(["disk velocity U_n / U∞ (free rotor)"] + [f"{v:.4f}" for v in m.u_disk])
    for xd in (3, 5, 7, 10):
        rows.append([f"centre-line u / U∞ at {xd} D"] + [f"{v:.4f}" for v in m[f"centre_{xd}D"]])
    for xd in (5, 7, 10):
        rows.append([f"rotor-averaged u / U∞ at {xd} D"] + [f"{v:.4f}" for v in m[f"rotor_avg_{xd}D"]])
    doc.table(rows, "Mesh study for the single unyawed rotor.", "meshres", widths=[3900, 1600, 1600, 1600])
    doc.fig("mesh_study.png", "Mesh study: centre-line velocity of the single unyawed rotor (left) and lateral "
            "profiles at hub height at 3, 7 and 10 D, compared with FLORIS.", "mesh")
    doc.p(f"The influence of the mesh on the main result of this work, the gain of total power by wake steering, "
          f"was checked directly by computing the pair at 0° and 20° on mesh D/12. The gain at 20° is "
          f"{pm.get('gain20_h8', float('nan')):+.2f} % on D/8 and {pm.get('gain20_h12', float('nan')):+.2f} % on D/12, "
          f"and the power ratio of the waked to the free turbine at 0° is {pm.get('P2_over_P1_yaw0_h8', float('nan')):.3f} "
          f"against {pm.get('P2_over_P1_yaw0_h12', float('nan')):.3f}. The differences are small compared with the "
          "differences between the CFD and the engineering model, and the production runs therefore use mesh D/8.")
    doc.h2("5.4  Calibration of the ambient turbulence length scale")
    doc.p("With the turbulence intensity fixed at 6 %, the ambient eddy viscosity and hence the wake recovery "
          "depend on the length scale ℓ ({E:amb}). Four values between 0.05 D and 0.25 D were tested on mesh D/8 "
          f"({{F:cal}}, {{T:cal}}). With ℓ = 0.25 D, a typical choice for turbulence length scales in engineering CFD, "
          f"the wake recovers far too fast: the rotor-averaged velocity at 7 D is {cal.rotor_avg_7D[0]:.3f} U∞. "
          f"Decreasing ℓ slows the recovery. The value ℓ = 0.07 D (17 m) gives {cal.rotor_avg_7D[2]:.3f} U∞ at 7 D, "
          f"within 1 % of FLORIS ({s['calibration']['rotor_avg_7D_floris']:.3f} U∞), and was adopted for all further "
          "simulations. With it the ambient eddy viscosity is ν_t,∞ = 2.8 · 10⁻³ U∞D, or 5.5 m²/s in full scale.")
    doc.p("This calibration deserves a comment. Its purpose is not to make the CFD agree with FLORIS everywhere but "
          "to start the comparison of the yawed cases from the same unyawed wake, so that differences in the yaw "
          "behaviour can be attributed to the yaw physics rather than to a different wake recovery. The "
          "calibration fixes one number at one position; the shape of the centre-line recovery remains different "
          f"({{F:cal}}). In particular, FLORIS predicts a much deeper near wake (u = 0.24 U∞ at 1 D) because the Gaussian "
          "model is not intended for the near wake, whereas the CFD shows the minimum velocity of about 0.53 U∞ at "
          "2–3 D expected for a smeared actuator disk; FLORIS then recovers faster beyond 7 D. The single-wake "
          "recovery of the CFD is therefore not an independent result; the dependence on yaw is.")
    doc.table([["ℓ / D", "ℓ [m]", "centre u/U∞ at 7 D", "centre u/U∞ at 10 D", "rotor-avg u/U∞ at 7 D"]] +
              [[f"{r.length_D:.2f}", f"{r.length_D * 242.24:.0f}", f"{r.centre_7D:.3f}", f"{r.centre_10D:.3f}",
                f"{r.rotor_avg_7D:.3f}"] for r in cal.itertuples()] +
              [["FLORIS", "–", "0.661", "0.778", f"{s['calibration']['rotor_avg_7D_floris']:.3f}"]],
              "Calibration of the ambient turbulence length scale (single unyawed rotor, mesh D/8).", "cal")
    doc.fig("calibration_length_scale.png", "Centre-line velocity for four ambient length scales compared with "
            "FLORIS (left) and the calibration target, the rotor-averaged velocity at 7 D (right).", "cal")

    # ================================================================== 6
    doc.chapter("6  Results for uniform inflow (phase B1)")
    doc.h2("6.1  Single yawed rotor: wake shape and deflection")
    doc.p("{F:planes} shows the hub-height velocity behind the single rotor for yaw angles of 0°, 10°, 20° and "
          "30° together with the wake centre lines of both models. The wake of the yawed rotor is deflected to the "
          "side opposite to the lateral component of the rotor normal, as expected from the direction of the side "
          "force on the flow. The deficit becomes weaker with increasing yaw because the yawed rotor extracts less "
          "momentum. The deflection grows quickly over the first diameters and continues to grow more slowly "
          "further downstream.")
    doc.fig("single_yaw_planes.png", "Hub-height velocity behind the single rotor at 0°, 10°, 20° and 30° yaw with "
            "the wake centre lines of OpenFOAM (black) and FLORIS (white, dashed).", "planes", width=520)
    doc.p(f"The deflection is compared quantitatively in {{F:defl}} and {{T:defl}}. At 7 D the CFD wake is deflected "
          f"by {dfl['10']['openfoam']:.2f} D, {dfl['20']['openfoam']:.2f} D and {dfl['30']['openfoam']:.2f} D for "
          f"10°, 20° and 30°, against {dfl['10']['floris']:.2f}, {dfl['20']['floris']:.2f} and "
          f"{dfl['30']['floris']:.2f} D in FLORIS, i.e. by 55–73 % of the FLORIS values. The relative difference is "
          "largest at small yaw angles and decreases at 30°. The rate of deflection far downstream is similar in "
          "both models; the difference originates mainly in the first four diameters, where FLORIS assumes an "
          "initial skew angle from the near-wake model of Bastankhah and Porté-Agel and the GCH model adds the "
          "transverse velocities of the shed vortices {R:bastankhah2016, king2021}.")
    doc.table([["Yaw", "OpenFOAM y_c(7 D)", "FLORIS y_c(7 D)", "Ratio"]] +
              [[f"{y}°", f"{dfl[str(y)]['openfoam']:.3f} D", f"{dfl[str(y)]['floris']:.3f} D",
                f"{dfl[str(y)]['openfoam'] / dfl[str(y)]['floris']:.2f}"] for y in (10, 20, 30)],
              "Lateral wake deflection at 7 D (magnitude of the deficit-weighted wake centre).", "defl")
    doc.fig("deflection.png", "Lateral wake deflection versus downstream distance for 10°, 20° and 30° yaw.",
            "defl", width=470)
    doc.p("{F:prof} compares lateral profiles at 3, 5, 7 and 10 D. For the unyawed rotor the two models agree "
          "closely from 5 D onwards, which is a consequence of the calibration; at 3 D FLORIS has a deeper and "
          "narrower deficit. For the yawed rotors the CFD profiles are shifted less, and they become skewed: the "
          "flank towards the deflection side is steeper, the opposite flank flatter. The Gaussian profiles of "
          "FLORIS remain symmetric by construction.")
    doc.fig("report_profiles_yaw.png", "Lateral profiles of the streamwise velocity at hub height behind the single "
            "rotor at 3, 5, 7 and 10 D for 0°, 10°, 20° and 30° yaw: OpenFOAM (solid) and FLORIS (dashed).", "prof")
    doc.p("The cross-sections in {F:xsec} show the three-dimensional wake. Behind the unyawed rotor the wake is "
          "circular and spreads axisymmetrically. Behind the rotor yawed by 30° the deficit is displaced laterally "
          "and becomes flattened on the side facing the deflection, with a slight kidney shape that is however "
          "much weaker than in LES of yawed rotors in a boundary layer {R:howland2016, bastankhah2016}. The in-plane "
          "velocities (see the animation in {F:anim_sec}) show a lateral flow across the whole wake region, driven "
          "by the side force, and a weak counter-rotating motion at the top and bottom edges. In steady RANS with "
          "a smeared disk and the eddy viscosity of the SST model, the shed vortices are diffused quickly, which "
          "explains both the weak curling and part of the smaller deflection.")
    doc.fig("report_cross_sections.png", "Cross-sections of the streamwise velocity at 2, 5, 8 and 11 D behind "
            "the single rotor at 0° (top) and 30° yaw (bottom), mirrored at the hub-height symmetry plane, looking "
            "downstream. The dashed circle marks the rotor projection.", "xsec")
    doc.fig("wake_cross_sections.gif", "Flight down the wake: cross-sections of the unyawed and the 30° yawed wake "
            "with the in-plane velocity vectors, from the rotor to 14 D (computed planes only).", "anim_sec", width=560)
    doc.h2("6.2  Single yawed rotor: thrust and power")
    doc.p("{T:single} lists the computed disk velocity, thrust coefficient and power of the single rotor. With "
          "the disk-velocity formulation, the thrust and power follow from the normal velocity at the disk and are "
          "results of the simulation. The thrust coefficient referred to the free-stream velocity falls from "
          "0.778 at 0° to 0.639 at 30°, i.e. by a factor of 0.82, which equals the square of the ratio of the normal "
          "disk velocities (0.907² = 0.82) and is clearly less than the factor cos²30° = 0.75 of the simplest "
          "momentum argument. The power ratio P(γ)/P(0) is 0.972, 0.889 and 0.745 for 10°, 20° and 30°. "
          f"Expressed as cos^p(γ), this corresponds to effective exponents of p = {pe['10']:.2f}, {pe['20']:.2f} and "
          f"{pe['30']:.2f} ({{F:ploss}}), compared with p = 1.88 in the FLORIS turbine definition and p = 3 from the "
          "simplest momentum argument. The exponent is not an input of the CFD model; it results from the reduction "
          "of the normal velocity at the yawed disk, U_n/U_n(0) = 0.991, 0.962 and 0.907. This independent agreement "
          "with the value derived for the IEA 15 MW turbine from blade-element calculations is one of the main "
          "verification results of this work.")
    single = [("0", 0.7742, 0.778, 1.0), ("10", 0.7670, 0.764, 0.9723), ("20", 0.7444, 0.719, 0.8889),
              ("30", 0.7019, 0.639, 0.7451)]
    doc.table([["Yaw", "U_n / U∞", "C_T (ref. U∞)", "P / P(0)", "P [MW]", "cos^1.88 γ"]] +
              [[f"{y}°", f"{u:.4f}", f"{c:.3f}", f"{p:.3f}", f"{6.389 * p:.2f}",
                f"{math.cos(math.radians(int(y))) ** 1.88:.3f}"] for y, u, c, p in single],
              "Single rotor in yaw: disk velocity, thrust coefficient and power (mesh D/8).", "single")
    doc.fig("report_power_loss.png", "Power of the single yawed rotor relative to the unyawed rotor, compared with "
            "cos^p(γ) for p = 1.88 (FLORIS), 2 and 3.", "ploss", width=430)
    doc.h2("6.3  Two turbines: power and wake steering gain")
    r0 = ofp.iloc[0]
    doc.p(f"For the unyawed pair 7 D apart, the downstream turbine produces {r0.P2_MW:.2f} MW against "
          f"{r0.P1_MW:.2f} MW for the free upstream turbine, a ratio of {r0.P2_MW / r0.P1_MW:.3f}. FLORIS gives "
          f"{flp.P2_MW.iloc[0]:.2f} MW, a ratio of {flp.P2_MW.iloc[0] / flp.P1_MW.iloc[0]:.3f}. The wake loss of "
          f"the pair is thus {100 * (1 - r0.P_total_MW / (2 * r0.P1_MW)):.0f} % of the power of two free turbines in "
          f"the CFD and {100 * (1 - flp.P_total_MW.iloc[0] / (2 * flp.P1_MW.iloc[0])):.0f} % in FLORIS, a "
          "considerable loss that motivates wake steering. The power of the upstream turbine is not affected by the "
          "downstream one (its disk velocity is the same as for the single rotor to four digits), so that upstream "
          "blockage effects are negligible at 7 D spacing.")
    doc.p("{T:pair} and {F:pair} show the powers as the upstream turbine is yawed. The upstream turbine loses power "
          "with the same law as the single rotor, and the curves of both models practically coincide, since both "
          "follow an effective exponent of about 1.9. The downstream turbine gains steadily as the wake moves away "
          f"from its rotor: from {r0.P2_MW:.2f} MW at 0° to {ofp.P2_MW.iloc[-1]:.2f} MW at 30° in the CFD and from "
          f"{flp.P2_MW.iloc[0]:.2f} to {flp.P2_MW[flp.yaw == 30].iloc[0]:.2f} MW in FLORIS. The CFD gain of the "
          "downstream turbine is smaller at 10° and similar at 20–30°.")
    rows = [["Yaw", "P1 OF", "P2 OF", "Total OF", "Gain OF", "P1 FLORIS", "P2 FLORIS", "Total FLORIS", "Gain FLORIS"]]
    for r in ofp.itertuples():
        fi = {c: float(np.interp(r.yaw, flp.yaw, flp[c])) for c in ("P1_MW", "P2_MW", "P_total_MW", "gain_percent")}
        rows.append([f"{r.yaw}°", f"{r.P1_MW:.2f}", f"{r.P2_MW:.2f}", f"{r.P_total_MW:.2f}", f"{r.gain_percent:+.1f} %",
                     f"{fi['P1_MW']:.2f}", f"{fi['P2_MW']:.2f}", f"{fi['P_total_MW']:.2f}", f"{fi['gain_percent']:+.1f} %"])
    doc.table(rows, "Power of the turbine pair (MW) and change of total power versus the yaw angle of the upstream "
              "turbine; OF = OpenFOAM (mesh D/8); FLORIS at 25° interpolated between 24° and 26°.", "pair", widths=[700, 960, 960, 1060, 1060, 1060, 1060, 1100, 1110])
    doc.fig("pair_power.png", "Power of both turbines (left) and change of the total power (right) versus the yaw "
            "angle of the upstream turbine.", "pair")
    doc.p(f"The total power reaches its maximum at {s['pair']['best_yaw_openfoam']}° in the CFD, with a gain of "
          f"{s['pair']['best_gain_openfoam']:+.1f} %, and at {s['pair']['best_yaw_floris']}° in FLORIS, with "
          f"{s['pair']['best_gain_floris']:+.1f} %. The optimum yaw angles agree within the resolution of the CFD "
          "sweep (5° steps around the optimum). The difference in gain, 0.9 percentage points at the optimum, is "
          "largest at small yaw angles: at 10° the CFD gives +1.5 % against +2.5 %. This is consistent with the "
          "smaller deflection of the CFD wake, which at small yaw angles moves only a small part of the deficit out "
          "of the downstream rotor. The optimum of the total power is flat: between 20° and 30° the CFD gain varies "
          "only between +4.5 % and +5.2 %, which is good news for practical control, where the wind direction is "
          "never known exactly.")
    doc.p("{F:pplanes} shows the hub-height flow for the unyawed pair and at the optimum. At 25° the deflected "
          "wake of the upstream turbine overlaps only the inner half of the downstream rotor. The hub-height "
          "inflow profiles of the downstream turbine ({F:pinflow}) show how the deficit moves out of the rotor "
          "with increasing yaw. The animation in {F:anim_yaw} shows the whole sequence.")
    doc.fig("pair_planes.png", "Hub-height velocity for the unyawed pair (top) and at the optimum yaw angle "
            "(bottom), with the computed powers.", "pplanes", width=560)
    doc.fig("report_pair_inflow.png", "Hub-height velocity profile 0.25 D upstream of the downstream turbine for "
            "the five yaw angles of the upstream turbine.", "pinflow", width=430)
    doc.fig("yaw_sweep.gif", "Wake of the turbine pair while the upstream turbine is yawed from 0° to 30°, with the "
            "change of total power. Frames between the computed angles are linear blends of the neighbouring "
            "solutions.", "anim_yaw", width=600)
