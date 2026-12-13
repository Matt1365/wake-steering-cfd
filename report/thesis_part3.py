"""Chapters 7-9: atmospheric boundary layer (phase B2), comparison, discussion, conclusions."""
import json
import math
import os

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RUNS = os.environ.get("WSC_RUNS", os.path.join(ROOT, "runs"))


def sens():
    """Uniform-inflow runs with l = 0.25 D (ambient eddy viscosity equal to the ABL value at hub height)."""
    try:
        m = {n: json.load(open(os.path.join(RUNS, n, "disk_history.json")))["ud"]
             for n in ("sens_L25_pair_yaw0_h8", "sens_L25_pair_yaw20_h8", "sens_L25_single_yaw20_h8")}
    except FileNotFoundError:
        return None
    tot = lambda u: u[0] ** 3 + u[1] ** 3  # noqa: E731
    out = {"gain20": 100 * (tot(m["sens_L25_pair_yaw20_h8"]) / tot(m["sens_L25_pair_yaw0_h8"]) - 1),
           "p2p1": (m["sens_L25_pair_yaw0_h8"][1] / m["sens_L25_pair_yaw0_h8"][0]) ** 3}
    p = os.path.join(ROOT, "results", "b2", "sensitivity.json")
    if os.path.exists(p):
        out.update(json.load(open(p)))
    return out


def build(doc, d):
    b2, s = d["b2"], d["summary"]
    if not b2:
        return
    ll = b2["log_law"]
    ed = b2["empty_domain"]
    sg = pd.DataFrame(b2["single"])
    pr = pd.DataFrame(b2["pair"]["b2"])
    dfl = b2["deflection_7D"]
    sn = sens()
    ofp = d["of_pair"]
    flsh = pd.read_csv(os.path.join(ROOT, "results", "floris", "pair_power_shear.csv"))
    nut_abl = 0.41 * ll["ustar"] * (150 / 242.24)
    nut_b1 = 0.09 ** 0.25 * math.sqrt(1.5 * 0.06 ** 2) * 0.07

    # ================================================================== 7
    doc.chapter("7  Results for atmospheric boundary-layer inflow (phase B2)")
    doc.p("Phase B1 used uniform inflow, which isolates the yaw physics but is far from the conditions of a real "
          "wind farm. Phase B2 repeats the single-rotor and pair simulations with the wind profile of a neutral "
          "atmospheric surface layer over rough ground, keeping the hub-height wind speed (8 m/s), the hub-height "
          "turbulence intensity (6 %), the actuator-disk model, the turbulence model and the mesh resolution "
          "unchanged. The differences between the two phases therefore show the effect of the inflow model.")
    doc.h2("7.1  Inflow profiles and boundary conditions")
    doc.p("The inflow follows the horizontally homogeneous surface layer of Richards and Hoxey {R:richards1993}, "
          "which was extended to k-ω models by Richards and Norris {R:richards2011} and applied to the SST model by "
          "Hu et al. {R:hu2013}:")
    doc.eq("U(z) = (u*/κ) ln((z + z₀)/z₀),   k = u*²/√C_μ,   ω(z) = u*/(√C_μ κ (z + z₀))", "loglaw")
    doc.p("With U(z_h) = U_hub and the turbulence intensity TI = √(2k/3)/U at hub height, the two conditions "
          "U(z_h) = 1 and TI(z_h) = 0.06 determine the friction velocity and the roughness length: "
          f"u* = {ll['ustar']:.4f} U_hub (0.32 m/s) and z₀ = {ll['z0_D']:.2e} D = {1000 * ll['z0_m']:.1f} mm, a value "
          "typical of a rough sea surface. The equivalent power-law exponent between half and one-and-a-half hub "
          f"heights is α = {ll['shear_exponent']:.3f}, which is used for the FLORIS comparison. Over the rotor the "
          "wind speed increases from 0.84 U_hub at the lowest blade tip to 1.06 U_hub at the highest, and the "
          "turbulence intensity decreases from 7.2 % to 5.7 %.")
    doc.p("The domain now extends from the ground (z = 0) to z = 4 D, without symmetry plane, with the hub at "
          "z_h = 0.619 D (150 m) and the lowest blade tip 0.12 D (30 m) above the ground. The uniform core reaches "
          "up to z = 1.5 D; on mesh D/8 the full domain has 156,816 cells. The inlet profiles of {E:loglaw} are "
          "prescribed cell face by cell face. The ground is a rough wall with the atmospheric wall function "
          "(nutkAtmRoughWallFunction with z₀) and standard wall functions for k and ω; the top boundary keeps the "
          "inflow values of velocity, k and ω; the sides are slip walls. The decay control of phase B1 is switched "
          "off, because in the surface layer the turbulence is produced by the shear of the wind profile itself. The "
          "ambient eddy viscosity at hub height is now determined by the surface-layer theory, ν_t = κ u* z_h = "
          f"{nut_abl:.4f} U_hub D, which is {nut_abl / nut_b1:.1f} times the value calibrated in phase B1 "
          f"({nut_b1:.4f}). This difference turns out to be important (Section 7.5).")
    doc.p("An empty domain without turbines was computed first to check that the profiles are maintained, a known "
          "difficulty of ABL simulations with RANS {R:hargreaves2007, juretic2014}. {F:b2in} and {T:b2empty} show "
          f"that the hub-height velocity changes by less than 0.1 % and the turbulence intensity by less than 0.03 "
          "percentage points over the 25 D length of the domain; the whole profiles at 7 D and 15 D lie on the inlet "
          "profile except for a small region within 0.2 D of the ground, where the first cell (15 m high) is "
          "affected by the wall function. The flow is therefore horizontally homogeneous to a very good "
          "approximation, and all changes found in the following are caused by the turbines.")
    doc.fig("b2_inflow.png", "Empty-domain test of the ABL inflow: velocity and turbulence intensity profiles at "
            "four streamwise positions compared with the prescribed log-law profile; the rotor height range is "
            "shaded.", "b2in")
    doc.table([["Position", "U(z_h) / U_hub", "TI(z_h) [%]"]] +
              [[f"x = {r['x_D']:g} D", f"{r['U_hub']:.4f}", f"{r['TI_hub_percent']:.2f}"] for r in ed],
              "Hub-height velocity and turbulence intensity in the empty domain.", "b2empty", widths=[3000, 3000, 3000])
    doc.p(f"The calibration of C_T′ was repeated in the ABL: with the thrust prescribed from the rotor-averaged "
          f"undisturbed velocity (0.990 U_hub) and C_T = 0.778, the disk velocity is 0.766 U_hub and C_T′ = 1.300, "
          "almost the same as in phase B1 on the same mesh (1.298). The sheared inflow therefore does not change "
          "the disk model.")
    doc.h2("7.2  Single rotor in the boundary layer")
    doc.p("{F:b2planes} shows the hub-height velocity behind the single rotor in the boundary layer with the wake "
          "centre lines of both phases, and {F:b2vert} the vertical plane through the unyawed rotor. The wake is "
          "now bounded below by the ground: its lower part, which starts only 30 m above the surface, merges with "
          "the slow flow near the ground and recovers more slowly than the upper part, which is exposed to the "
          "faster flow above. At hub height the centre-line velocity of the unyawed rotor is 0.645 U_hub at 7 D "
          "and 0.717 U_hub at 10 D, very close to phase B1 (0.649 and 0.709). The rotor-averaged velocity at 7 D, "
          f"normalised by the undisturbed rotor-averaged velocity, is 0.717, against 0.741 in phase B1: averaged over "
          "the rotor, the wake in the boundary layer is somewhat deeper.")
    doc.fig("b2_single_planes.png", "ABL inflow: hub-height velocity behind the single rotor at 0°, 10°, 20° and "
            "30° yaw, with the wake centre lines of phase B2 (black) and phase B1 (white, dashed).", "b2planes", width=520)
    doc.fig("b2_vertical_plane.png", "ABL inflow: velocity in the vertical plane through the axis of the unyawed "
            "rotor.", "b2vert")
    doc.p(f"The power of the yawed rotor is almost unchanged by the boundary layer ({{T:b2single}}): P(γ)/P(0) = "
          f"{sg.P_rel[1]:.3f}, {sg.P_rel[2]:.3f} and {sg.P_rel[3]:.3f} for 10°, 20° and 30°, corresponding to "
          f"exponents p = {sg.p_exponent[1]:.2f}, {sg.p_exponent[2]:.2f} and {sg.p_exponent[3]:.2f}, slightly below "
          "the values of phase B1. The loss of power by yaw is a property of the rotor and its induction and does "
          "not depend on the inflow profile, as assumed by the engineering model.")
    doc.table([["Yaw", "U_n / U_hub", "C_T (ref. rotor-avg.)", "P / P(0)", "p (cos^p)", "P / P(0), B1"]] +
              [[f"{int(r.yaw)}°", f"{r.ud:.4f}", f"{r.ct_ref:.3f}", f"{r.P_rel:.3f}",
                "–" if r.yaw == 0 else f"{r.p_exponent:.2f}", f"{s['single_power_yaw'][str(int(r.yaw))]:.3f}"]
               for r in sg.itertuples()],
              "Single rotor in yaw with ABL inflow (mesh D/8).", "b2single")
    doc.p(f"The wake deflection, by contrast, is clearly smaller in the boundary layer ({{F:b2defl}}, {{T:b2defl}}). "
          f"At 7 D the hub-height wake centre is displaced by {dfl['10']['b2']:.2f}, {dfl['20']['b2']:.2f} and "
          f"{dfl['30']['b2']:.2f} D for 10°, 20° and 30°, which is about 70 % of the uniform-inflow values and 40–55 % "
          "of FLORIS. The cross-sections in {F:b2xsec} show why the hub-height centre is not the whole story. The "
          "yawed wake becomes tilted: its upper part is displaced to the side opposite to the rotor normal as in "
          "phase B1, while its lower part, close to the ground, is hardly displaced and even shifts slightly the other "
          "way. The wake thus takes an inclined, crescent-like shape in the cross-section. Asymmetric yawed wakes "
          "in sheared inflow have been reported in wind tunnel experiments {R:bartl2018, bastankhah2016} and "
          "large-eddy simulations {R:martinez2019}; in the present RANS solution the effect is caused by the "
          "different lateral transport in the fast upper and the slow lower part of the wake and by the ground, which "
          "suppresses the lateral motion near the surface. The animation in {F:b2anim} follows the cross-section "
          "down the wake.")
    doc.table([["Yaw", "B2 (ABL)", "B1 (uniform)", "FLORIS", "B2 / B1", "B2 / FLORIS"]] +
              [[f"{y}°", f"{dfl[str(y)]['b2']:.3f} D", f"{dfl[str(y)]['b1']:.3f} D", f"{dfl[str(y)]['floris']:.3f} D",
                f"{dfl[str(y)]['b2'] / dfl[str(y)]['b1']:.2f}", f"{dfl[str(y)]['b2'] / dfl[str(y)]['floris']:.2f}"]
               for y in (10, 20, 30)],
              "Hub-height wake deflection at 7 D in both phases and in FLORIS.", "b2defl")
    doc.fig("b2_deflection.png", "Hub-height wake deflection versus downstream distance: phase B2 (solid), phase "
            "B1 (dashed) and FLORIS (dotted).", "b2defl", width=470)
    doc.fig("b2_cross_sections.png", "ABL inflow: velocity deficit relative to the undisturbed boundary layer in "
            "cross-sections at 2, 5, 8 and 11 D behind the rotor at 0° (top) and 30° yaw (bottom), looking "
            "downstream; the dashed circle marks the rotor.", "b2xsec")
    doc.fig("wake_cross_sections_abl.gif", "ABL inflow: flight down the wake of the unyawed and the 30° yawed rotor, "
            "velocity deficit and in-plane velocity (computed planes only).", "b2anim", width=560)
    doc.h2("7.3  Turbine pair in the boundary layer")
    r0 = pr.iloc[0]
    best = pr.loc[pr.gain_percent.idxmax()]
    doc.p(f"For the unyawed pair the downstream turbine produces {r0.P2_MW / r0.P1_MW:.3f} times the power of the "
          f"free turbine, less than in phase B1 ({s['pair']['P2_over_P1_yaw0']['openfoam']:.3f}) and in FLORIS with "
          f"shear ({b2['pair']['P2_over_P1_yaw0_floris_shear']:.3f}). The powers are again scaled with the FLORIS "
          f"power of the free turbine, now {flsh.P1_MW.iloc[0]:.2f} MW with the sheared inflow (the rotor-averaged "
          "cube of the velocity is smaller than with uniform inflow).")
    rows = [["Yaw", "P1 B2", "P2 B2", "Total B2", "Gain B2", "Gain B1", "Gain FLORIS (shear)"]]
    for r in pr.itertuples():
        g1 = float(ofp[ofp.yaw == r.yaw].gain_percent.iloc[0])
        gf = float(np.interp(r.yaw, flsh.yaw, flsh.gain_percent))
        rows.append([f"{int(r.yaw)}°", f"{r.P1_MW:.2f}", f"{r.P2_MW:.2f}", f"{r.P_total_MW:.2f}",
                     f"{r.gain_percent:+.2f} %", f"{g1:+.2f} %", f"{gf:+.2f} %"])
    doc.table(rows, "Power of the turbine pair with ABL inflow (MW) and the change of total power in both phases "
              "and in FLORIS with power-law shear.", "b2pair", widths=[800, 1250, 1250, 1300, 1300, 1300, 1870])
    doc.p(f"The result of the yaw sweep differs markedly from phase B1 ({{T:b2pair}}, {{F:b2pair}}). The upstream "
          "turbine loses power as before, but the downstream turbine gains much less, because the wake moves out of "
          "its rotor more slowly and its lower part stays in front of the rotor. The total power increases only "
          f"slightly, with a maximum of {best.gain_percent:+.2f} % at {int(best.yaw)}°, and decreases below the "
          f"unyawed value at 30° ({pr.gain_percent.iloc[-1]:+.2f} %). FLORIS with the equivalent shear predicts "
          f"almost the same gain as without shear, {b2['pair']['best_gain_floris_shear']:+.1f} % at "
          f"{b2['pair']['best_yaw_floris_shear']}°, because in the engineering model the shear changes the inflow "
          "of both turbines in the same way but neither the deflection nor the wake shape.")
    pm = b2.get("pair_mesh_check")
    if pm:
        doc.p(f"On mesh D/12 the gain at 20° is {pm['gain20_h12']:+.2f} % against {pm['gain20_h8']:+.2f} % on D/8, "
              "which confirms that the small gain is not a resolution effect.")
    doc.fig("b2_pair_power.png", "Power of the downstream turbine relative to the free turbine (left) and change of "
            "total power (right) versus the yaw angle of the upstream turbine, for both phases and FLORIS with and "
            "without shear.", "b2pair")
    doc.fig("b2_pair_planes.png", "ABL inflow: hub-height velocity for the unyawed pair (top) and at the yaw angle "
            "of maximum total power (bottom).", "b2pplanes", width=560)

    doc.h2("7.4  Comparison of the two phases")
    doc.p("{T:compare} collects the key numbers of both phases and of the engineering model. Three groups of results "
          "can be distinguished. First, the quantities that depend on the rotor alone, the thrust and power of the "
          "yawed rotor, agree between both phases and with FLORIS. Second, the unyawed wake loss of the pair is "
          "similar in all four columns, with differences of a few percentage points that reflect the different "
          "wake recovery. Third, the quantities that depend on the deflection, and therefore on the transport of the "
          "lateral momentum by the wake, differ strongly: the deflection at 7 D decreases from FLORIS to phase B1 to "
          "phase B2, and with it the gain of wake steering.")
    rows = [["Quantity", "FLORIS (no shear)", "FLORIS (shear)", "OpenFOAM B1", "OpenFOAM B2"],
            ["P(20°)/P(0), single rotor", f"{math.cos(math.radians(20)) ** 1.88:.3f}", f"{math.cos(math.radians(20)) ** 1.88:.3f}",
             f"{s['single_power_yaw']['20']:.3f}", f"{sg.P_rel[2]:.3f}"],
            ["P2/P1 at 0°", f"{s['pair']['P2_over_P1_yaw0']['floris']:.3f}", f"{b2['pair']['P2_over_P1_yaw0_floris_shear']:.3f}",
             f"{s['pair']['P2_over_P1_yaw0']['openfoam']:.3f}", f"{b2['pair']['P2_over_P1_yaw0_b2']:.3f}"],
            ["deflection at 7 D, 20°", f"{dfl['20']['floris']:.2f} D", "–", f"{dfl['20']['b1']:.2f} D", f"{dfl['20']['b2']:.2f} D"],
            ["best yaw angle", f"{s['pair']['best_yaw_floris']}°", f"{b2['pair']['best_yaw_floris_shear']}°",
             f"{s['pair']['best_yaw_openfoam']}°", f"{b2['pair']['best_yaw_b2']}°"],
            ["maximum gain", f"{s['pair']['best_gain_floris']:+.1f} %", f"{b2['pair']['best_gain_floris_shear']:+.1f} %",
             f"{s['pair']['best_gain_openfoam']:+.1f} %", f"{b2['pair']['best_gain_b2']:+.1f} %"]]
    doc.table(rows, "Key results of both phases and of the engineering model.", "compare",
              widths=[2800, 1550, 1550, 1550, 1620])
    doc.h2("7.5  Why is the steering gain so much smaller in the boundary layer?")
    doc.p("Two mechanisms change between the phases: the inflow becomes sheared and bounded by the ground, and the "
          f"ambient eddy viscosity at hub height increases by a factor of {nut_abl / nut_b1:.1f}, from the calibrated "
          "value of phase B1 to the surface-layer value κu*z_h. A higher eddy viscosity diffuses the lateral momentum "
          "that the side force of the yawed rotor imparts to the wake, and the shed streamwise vorticity, more "
          "quickly, which reduces the deflection; it also widens the wake.")
    if sn:
        doc.p("To separate the two mechanisms, the uniform-inflow cases of phase B1 were recomputed with the ambient "
              "length scale ℓ = 0.25 D, for which the ambient eddy viscosity "
              f"({0.09 ** 0.25 * math.sqrt(1.5 * 0.06 ** 2) * 0.25:.4f} U∞D) is practically equal to the ABL value at hub "
              "height, each with its own calibrated C_T′: the pair at 0° and 20° and the single rotor at 20°. "
              f"The single-rotor wake is then deflected by {sn['deflection20_7D']:.2f} D at 7 D, against "
              f"{dfl['20']['b1']:.2f} D with ℓ = 0.07 D and {dfl['20']['b2']:.2f} D in the boundary layer, while the power "
              f"loss of the yawed rotor is unchanged (P(20°)/P(0) = {sn['P20_rel']:.3f}). The deflection is therefore "
              "controlled mainly by the ambient eddy viscosity at hub height, which diffuses the lateral momentum of the "
              "wake: with the same eddy viscosity, uniform inflow and boundary layer give similar deflections.")
        doc.p("The wake recovery, however, behaves differently. With ℓ = 0.25 D in uniform inflow the wake recovers so "
              f"fast that the waked turbine already produces {sn['p2p1']:.2f} of the free turbine's power at 0°; there is "
              f"little deficit left to steer, and yawing by 20° reduces the total power by {abs(sn['gain20']):.1f} %. In "
              f"the boundary layer the waked turbine produces only {b2['pair']['P2_over_P1_yaw0_b2']:.2f} of the free power, "
              "a deep wake similar to phase B1, although the eddy viscosity at hub height is the same as in the "
              "ℓ = 0.25 D case. In the surface layer the eddy viscosity decreases towards the ground in proportion to the "
              "height, and the ground blocks the entrainment from below, so that the lower half of the wake recovers "
              "slowly. The boundary layer thus combines a deep, slowly recovering wake, which makes wake steering "
              "worthwhile, with a high eddy viscosity at hub height, which reduces the deflection that is needed to "
              "exploit it. Neither effect can be reproduced in uniform inflow by the choice of a single length scale.")
        g20 = lambda df: float(df[df.yaw == 20].gain_percent.iloc[0])  # noqa: E731
        doc.table([["Case", "ν_t,∞ at hub [U∞D]", "deflection 7 D, 20°", "P2/P1 at 0°", "gain at 20°"],
                   ["B1, uniform, ℓ = 0.07 D", f"{nut_b1:.4f}", f"{dfl['20']['b1']:.2f} D",
                    f"{s['pair']['P2_over_P1_yaw0']['openfoam']:.3f}", f"{g20(ofp):+.2f} %"],
                   ["uniform, ℓ = 0.25 D", f"{0.09 ** 0.25 * math.sqrt(1.5 * 0.06 ** 2) * 0.25:.4f}",
                    f"{sn['deflection20_7D']:.2f} D", f"{sn['p2p1']:.3f}", f"{sn['gain20']:+.2f} %"],
                   ["B2, boundary layer", f"{nut_abl:.4f}", f"{dfl['20']['b2']:.2f} D",
                    f"{b2['pair']['P2_over_P1_yaw0_b2']:.3f}", f"{g20(pr):+.2f} %"]],
                  "Sensitivity of deflection, wake loss and steering gain to the ambient eddy viscosity and the inflow.",
                  "sens", widths=[2700, 1700, 1700, 1400, 1570])
    doc.p("This sensitivity is the central finding of phase B2. In RANS, the eddy viscosity of the ambient flow is "
          "not a free parameter in a surface layer: it follows from the log law that is needed to keep the profiles "
          "horizontally homogeneous. With the standard k-ω SST model it is large enough to damp the yaw-induced "
          "lateral flow and the shed vortices strongly, which LES and experiments show to persist for many diameters "
          "{R:howland2016, bastankhah2016, king2021}. The small gain of phase B2 should therefore not be read as a "
          "prediction that wake steering does not work in the atmospheric boundary layer, but as a demonstration "
          "that a standard isotropic eddy-viscosity model cannot represent the transport mechanisms on which wake "
          "steering relies, and that RANS predictions of wake steering are highly sensitive to the ambient turbulence "
          "model.")

    # ================================================================== 8
    doc.chapter("8  Discussion")
    doc.h2("8.1  What the RANS model reproduces")
    doc.p("Several results of this work are robust and independent of the calibration. The power loss of a yawed "
          "rotor computed from the disk-averaged normal velocity follows cos^p(γ) with p ≈ 1.8–2.0 in both phases, in "
          "agreement with the exponent of 1.88 that FLORIS uses for the IEA 15 MW turbine and with the range reported "
          "in the literature. This is a non-trivial result: the simplest momentum argument gives p = 3, and the "
          "reduction to p ≈ 2 results from the computed increase of the induction through the yawed disk. The thrust of "
          "a turbine in a wake is likewise a result, because the C_T′ formulation uses the local disk velocity; the "
          "power ratio of the waked to the free turbine at 7 D (0.40 in B1, 0.35 in B2) lies on either side of the "
          "engineering value of 0.38. The method itself is verified: thrust iteration converged to 10⁻⁴, mesh "
          "independence within 0.8 % for the rotor-averaged wake velocity and within 0.3 percentage points for the "
          "steering gain, horizontally homogeneous ABL profiles, and a disk representation that is independent of the "
          "yaw angle.")
    doc.h2("8.2  Wake deflection")
    doc.p("The main difference to the engineering model is the wake deflection: 55–75 % of FLORIS in uniform inflow "
          "and 40–55 % in the boundary layer. Several causes contribute:")
    doc.bullets([
        "Turbulence model: the isotropic eddy viscosity of two-equation models over-predicts the mixing in the "
        "wake shear layer {R:vanderlaan2015} and diffuses the streamwise vortices that a yawed rotor sheds "
        "{R:howland2016, shapiro2018}. These vortices advect the wake laterally and are responsible for a large "
        "part of the deflection and for the curled shape in LES; in the RANS solutions the counter-rotating motion "
        "is weak and the curling is barely visible.",
        "Rotor model: the actuator disk without rotation and with a force kernel spread over about three cells "
        "in the axial direction produces a smoother shear layer and weaker shed vorticity than an actuator line. "
        "The near-wake deflection of the CFD is already smaller than in FLORIS in the first diameters.",
        "Engineering model: the GCH model includes an initial skew angle from near-wake theory and the "
        "transverse velocities of the curled-wake model, both calibrated on LES of rotating rotors "
        "{R:bastankhah2016, king2021}. These are physically sound, but they are themselves models with an "
        "uncertainty of their own, as the spread of the near-wake estimates in Section 3.2 illustrates.",
        "Definition of the deflection: the deficit-weighted centre at hub height is a convenient single number, "
        "but for a tilted or curled wake the hub-height centre differs from the centre of the deficit over the "
        "rotor area, as the ABL cross-sections show.",
    ])
    doc.p("Without LES or measurements for exactly this configuration, it cannot be decided from this study alone "
          "how much of the difference is due to each side. The literature on yawed wakes indicates that LES "
          "deflections are well represented by models of the FLORIS type {R:king2021, martinez2019}, which suggests "
          "that the RANS model under-predicts the deflection.")
    doc.h2("8.3  Implications for wake steering and for its modelling")
    doc.p("For a controller designer, the results give three messages. First, the optimum yaw angle in uniform "
          "inflow is about the same in CFD and FLORIS (25° against 24°), and the optimum is flat, so that set points "
          "are robust against moderate model errors. Second, the magnitude of the gain depends on the wake model: in "
          "the most favourable comparison the RANS gain is 15 % lower than the FLORIS gain at the optimum and 40 % "
          "lower at 10°; with the standard ABL treatment it nearly vanishes. Third, the field campaigns reviewed in "
          "Section 2.4 found gains that were sometimes in line with model predictions {R:fleming2019} and sometimes "
          "inconsistent {R:doekemeijer2021}; the strong sensitivity of the deflection to the turbulence model and "
          "inflow found here is one possible reason why model-based predictions and field results can disagree.")
    doc.p("For CFD-based studies of wake steering, the results argue for (i) calibrating or modifying the "
          "turbulence model for wake flows, for example with the k-ε-fP limiter {R:vanderlaan2015b} or by limiting the "
          "eddy viscosity in the wake, (ii) checking the result against LES for at least one case, (iii) reporting "
          "the ambient eddy viscosity together with the turbulence intensity, since the latter alone does not define "
          "the RANS inflow, and (iv) representing yawed disks with a smooth kernel, since a stair-stepped disk changes "
          "its effective size with the yaw angle.")
    doc.h2("8.4  Limitations")
    doc.bullets([
        "Steady RANS with an isotropic eddy-viscosity model; no LES or measurement data for this configuration.",
        "Actuator disk without rotation, tower and nacelle; wake rotation and its interaction with yaw (the sign "
        "dependence of the deflection on the yaw direction) are not represented.",
        "One wind speed (8 m/s, below rated), one turbulence intensity and one spacing (7 D); a single row of two "
        "turbines, so that secondary steering of further turbines is not covered.",
        "Neutral stratification and no wind veer in phase B2; the Coriolis force and stable or unstable "
        "conditions, under which wake steering is most valuable, are not included.",
        "Power from the cube of the disk velocity with a constant C_P′, which corresponds to constant tip-speed ratio "
        "and pitch; the controller of the real turbine is not modelled.",
        "The Fluent set-up was generated but not run.",
    ])

    # ================================================================== 9
    doc.chapter("9  Conclusions and outlook")
    doc.p("A transparent RANS workflow for the wake steering of the IEA 15 MW reference turbine was developed in "
          "OpenFOAM and compared with the FLORIS engineering model for a single yawed rotor and a pair of turbines "
          "seven diameters apart, first with uniform inflow (phase B1) and then with the inflow of a neutral "
          "atmospheric boundary layer (phase B2). The main conclusions are:")
    doc.numbered([
        "An actuator disk with a disk-velocity based thrust (C_T′ calibrated per mesh) and a smooth force kernel "
        "treats free, yawed and waked rotors consistently. A stair-stepped disk of cells, by contrast, changes its "
        "volume by up to 15 % with the yaw angle and makes the power of a yawed rotor depend on the mesh topology.",
        "The method is verified: the thrust iteration converges in four outer steps, the rotor-averaged wake velocity "
        "at 7 D changes by 0.8 % between meshes with 121k and 674k cells, and the steering gain by 0.3 percentage "
        "points between D/8 and D/12; the ABL profiles are maintained through the empty domain within 0.1 %.",
        "The power loss of a yawed rotor follows cos^p(γ) with p = 1.8–2.0 in both phases, consistent with the value "
        "of 1.88 used by FLORIS, without being imposed.",
        f"With uniform inflow, the CFD finds the optimum yaw angle at {s['pair']['best_yaw_openfoam']}° with a gain of "
        f"{s['pair']['best_gain_openfoam']:+.1f} % of total power, against {s['pair']['best_yaw_floris']}° and "
        f"{s['pair']['best_gain_floris']:+.1f} % in FLORIS. The wake is deflected by 55–75 % of the FLORIS value, which "
        "reduces the gain at small yaw angles.",
        f"With ABL inflow and the standard surface-layer treatment, the deflection drops further and the gain to "
        f"{b2['pair']['best_gain_b2']:+.1f} % at {b2['pair']['best_yaw_b2']}°, while FLORIS with shear predicts "
        f"{b2['pair']['best_gain_floris_shear']:+.1f} %. The yawed wake becomes tilted, with its lower part held near "
        "the rotor axis by the ground. A sensitivity study shows that the higher ambient eddy viscosity of the "
        "surface layer reduces the deflection, while the ground keeps the lower part of the wake deep: RANS "
        "predictions of wake steering are highly sensitive to the ambient turbulence model.",
    ], instance=4)
    doc.p("The work can be extended in several directions. The most important is a comparison with LES of the same "
          "configuration, which would decide how much of the deflection difference is due to the turbulence model. "
          "Modified turbulence models for wakes, an actuator line or a rotating actuator disk with blade-element "
          "forces, more wind speeds and spacings, a row of three or more turbines to capture secondary steering, and "
          "stable stratification with wind veer are natural next steps. The Fluent set-up provided with this work "
          "allows an independent cross-check of the phase B1 results with a commercial solver. Finally, the fast "
          "post-processing and the reproducible workflow make the CFD model suitable for training a data-driven "
          "surrogate of the yawed wake that could be compared directly with the engineering models.")
