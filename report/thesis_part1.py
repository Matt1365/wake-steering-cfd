"""Chapters 1-4: introduction, literature review, theory, numerical method."""
import math


def build(doc, d):
    s, fl = d["summary"], d["floris"]
    ofp, flp = d["of_pair"], d["fl_pair"]
    best_of, best_fl = s["pair"]["best_gain_openfoam"], s["pair"]["best_gain_floris"]
    yaw_of, yaw_fl = s["pair"]["best_yaw_openfoam"], s["pair"]["best_yaw_floris"]
    a0 = 0.5 * (1 - math.sqrt(1 - 0.778))

    # ================================================================== 1
    doc.chapter("1  Introduction")
    doc.h2("1.1  Motivation")
    doc.p("Wind energy has become one of the main pillars of the transition to a low-carbon electricity system, and "
          "the largest share of new capacity is installed in wind farms with tens to hundreds of turbines, more and "
          "more of them offshore. Grouping turbines reduces the cost of foundations, cables, grid connection and "
          "maintenance, but it also couples the turbines aerodynamically: every rotor extracts momentum from the "
          "wind and leaves behind a wake of slower and more turbulent air. A turbine standing in that wake receives "
          "less kinetic energy and produces less power. In large offshore farms the resulting wake losses amount to "
          "roughly 10–20 % of the annual energy production, and for wind directions aligned with a row of turbines "
          "the second turbine can lose half of its power or more {R:barthelmie2009, stevens2017, porteagel2020}. "
          "Understanding and reducing these losses is therefore listed among the grand challenges of wind energy "
          "science {R:gwec, meyers2022}.")
    doc.p("Conventionally every turbine is controlled to maximise its own power, independently of its neighbours. "
          "Wind farm flow control abandons this greedy strategy and coordinates the turbines so that the farm as a "
          "whole produces more {R:meyers2022}. The most mature concept is wake steering: an upstream turbine is "
          "deliberately misaligned with the wind (yawed), so that its rotor thrust acquires a lateral component and "
          "deflects the wake sideways. The yawed turbine loses some power, approximately in proportion to "
          "cos^p(γ) of the yaw angle γ with an exponent p between about 1.4 and 3, but the downstream turbine is "
          "freed from part of the wake deficit and gains more than its neighbour loses. Wind tunnel experiments, "
          "large-eddy simulations and, since 2017, several field campaigns at commercial wind farms have "
          "demonstrated this effect {R:adaramola2011, fleming2014, gebraad2016, fleming2019, howland2019, doekemeijer2021}.")
    doc.p("The design of a wake-steering controller relies on fast engineering wake models, which are evaluated "
          "thousands of times within an optimisation. The most widely used open-source tool is FLORIS, developed "
          "at the US National Renewable Energy Laboratory {R:floris}, which combines a self-similar Gaussian velocity "
          "deficit with analytical deflection models and, since 2021, with corrections for the secondary effects "
          "of the vortices that a yawed rotor sheds {R:bastankhah2016, king2021}. These models are calibrated on "
          "large-eddy simulations and measurements. Computational fluid dynamics (CFD) of the Reynolds-averaged "
          "Navier–Stokes (RANS) type sits between the two: it resolves the three-dimensional mean flow at a cost "
          "that allows parameter sweeps on a workstation, but its accuracy for yawed wakes depends strongly on the "
          "turbulence model and on how the rotor is represented {R:sanderse2011, vanderlaan2015}.")
    doc.h2("1.2  Objectives")
    doc.p("This work builds a transparent and fully reproducible RANS workflow for wake steering of a modern "
          "offshore turbine and compares it with the engineering model that is used for controller design. The "
          "specific objectives are:")
    doc.numbered([
        "to set up an actuator-disk RANS model of the IEA 15 MW reference turbine {R:gaertner2020} in OpenFOAM "
        "{R:weller1998} that treats aligned and yawed rotors, and rotors in a wake, consistently;",
        "to verify the model (iterative convergence, mesh independence, representation of the yawed disk) and to "
        "calibrate its single free parameter against the engineering model for the unyawed single wake;",
        "to compute the wake of a single yawed rotor (deflection, deficit, power loss) for yaw angles from 0° to "
        "30° and to compare it with FLORIS;",
        "to compute two turbines seven diameters apart and determine the yaw angle that maximises their combined "
        "power, again in comparison with FLORIS;",
        "to repeat the comparison with a more realistic sheared, neutral atmospheric boundary-layer inflow over "
        "rough ground (phase B2) and to quantify how the inflow model changes the conclusions;",
        "to provide the set-up for an independent cross-check with the commercial solver Ansys Fluent.",
    ])
    doc.h2("1.3  Scope and approach")
    doc.p(f"All simulations use the IEA 15 MW turbine (rotor diameter D = 242.24 m, hub height 150 m) at a hub-height "
          f"wind speed of 8 m/s, below rated speed, where the thrust coefficient is C_T = 0.778 and the power is "
          f"{fl['power_single_MW']:.2f} MW. The ambient turbulence intensity is 6 %. Phase B1 uses uniform inflow "
          "without shear, which isolates the effect of yaw and allows the hub-height plane to be treated as a plane "
          "of symmetry; phase B2 adds the logarithmic wind profile of a neutral atmospheric surface layer and the "
          "ground. The turbines are modelled as actuator disks, the turbulence by the k-ω SST model {R:menter1994}. "
          "The engineering reference is FLORIS version 4 with the Gauss-curl-hybrid model {R:king2021}.")
    doc.p(f"The main results can be stated at the outset. The RANS model finds the optimum yaw angle of the pair at "
          f"{yaw_of}°, against {yaw_fl}° in FLORIS, with a gain of total power of {best_of:+.1f} % against "
          f"{best_fl:+.1f} %. It reproduces the power loss of the yawed rotor with an effective exponent p of 1.8–2.0, "
          "without assuming it, and the power ratio of the waked to the free turbine within 0.02. Its wake, "
          "however, is deflected less than in FLORIS, by 55–75 %, so that the gain at small yaw angles is smaller. "
          "The reasons, and the influence of the sheared inflow, are discussed in the later chapters.")
    doc.h2("1.4  Outline")
    doc.p("Chapter 2 reviews the literature on wind turbine wakes, their engineering models, yawed wakes and wake "
          "steering, and the use of CFD for these flows. Chapter 3 summarises the theory: momentum theory of the "
          "aligned and yawed actuator disk, the RANS equations with the k-ω SST model, and the engineering model. "
          "Chapter 4 describes the numerical method in detail, including the mesh generator, the smooth force "
          "kernel, the thrust iteration and the calibration. Chapter 5 presents verification and calibration, "
          "Chapter 6 the results for uniform inflow (phase B1), Chapter 7 the results for the atmospheric boundary "
          "layer (phase B2) and the comparison of both phases. Chapter 8 discusses the findings and their "
          "limitations, and Chapter 9 concludes. The appendices list the run matrix, the solver settings and the "
          "Fluent set-up.")

    # ================================================================== 2
    doc.chapter("2  Literature review")
    doc.h2("2.1  Structure of a wind turbine wake")
    doc.p("The wake of a wind turbine is conventionally divided into a near wake and a far wake {R:vermeer2003, "
          "crespo1999}. In the near wake, extending about two to four diameters downstream, the flow is dominated "
          "by the rotor geometry: the pressure behind the rotor recovers, the wake expands, tip vortices form a "
          "helical shear layer and the hub and tower leave their own signatures. The velocity deficit in this region "
          "has a top-hat or double-humped shape. Momentum theory predicts that the induction factor doubles from "
          "the rotor plane to the end of the pressure recovery, so that the minimum velocity in the near wake is "
          "considerably lower than at the rotor. In the far wake the shear layer has grown to the wake centre, the "
          "details of the rotor are forgotten, and the velocity deficit becomes approximately self-similar with a "
          "Gaussian shape whose width grows almost linearly with distance and whose depth decays.")
    doc.p("The recovery of the wake is controlled by turbulent mixing with the surrounding flow. Ambient "
          "turbulence of the atmospheric boundary layer and the turbulence generated in the shear layer of the wake "
          "itself both contribute; higher ambient turbulence leads to faster recovery and shorter wakes. Wakes "
          "therefore recover considerably more slowly offshore, where the sea surface is smooth and the turbulence "
          "intensity low, than over land {R:barthelmie2009, porteagel2020}. In wind farms the wakes of many turbines "
          "merge and interact with the boundary layer as a whole, which leads to the concept of the wind farm as a "
          "canopy that extracts momentum from the atmosphere {R:calaf2010, stevens2017}.")
    doc.h2("2.2  Engineering wake models")
    doc.p("The first analytical wake model, due to Jensen {R:jensen1983} and Katić et al. {R:katic1986}, assumes a "
          "top-hat velocity deficit in a wake that expands linearly with a wake decay constant, and conservation of "
          "mass across the wake. Its simplicity made it the standard in wind farm design software for decades. "
          "Frandsen et al. {R:frandsen2006} derived a top-hat model from momentum conservation. Bastankhah and "
          "Porté-Agel {R:bastankhah2014} replaced the top hat by a Gaussian profile, derived the maximum deficit "
          "from conservation of mass and momentum, and showed much better agreement with wind tunnel data and "
          "large-eddy simulations. The Gaussian model is the basis of most present engineering tools; its wake "
          "growth rate is related to the local turbulence intensity {R:niayifar2016}. The deficits of several "
          "turbines are combined by superposition rules, of which the sum of squares and linear superposition are "
          "the most common.")
    doc.p("These models are steady and kinematic: they predict the time-averaged velocity at hub height or over a "
          "rotor disk from a few parameters, in milliseconds. Their accuracy depends on the calibration of the wake "
          "growth rate, and they cannot by themselves describe effects that change the topology of the wake, such "
          "as the curling of a yawed wake. Their speed nevertheless makes them indispensable for layout optimisation "
          "and controller design.")
    doc.h2("2.3  Wakes of yawed rotors")
    doc.p("When a rotor is yawed by an angle γ, the thrust force, which acts normal to the rotor plane, acquires a "
          "lateral component T sin γ. By momentum conservation the wake is deflected in the opposite direction. "
          "Early wind tunnel experiments confirmed the deflection and its dependence on yaw angle and thrust "
          "{R:medici2006}, and Adaramola and Krogstad {R:adaramola2011} showed with two model turbines that yawing "
          "the upstream turbine can increase the combined power. Jiménez et al. {R:jimenez2010} used large-eddy "
          "simulation with an actuator disk to characterise the deflection and proposed a simple model in which "
          "the initial skew angle of the wake is proportional to C_T cos²γ sin γ and the wake expands linearly. "
          "This model formed the basis of the first version of FLORIS {R:gebraad2016}.")
    doc.p("Bastankhah and Porté-Agel {R:bastankhah2016} carried out detailed stereoscopic PIV measurements behind a "
          "yawed model turbine in a turbulent boundary layer. They derived the initial wake skew angle from a "
          "budget of mass and momentum in the near wake, θ ≈ 0.3γ/cos γ · (1 − √(1 − C_T cos γ)), introduced a "
          "potential core whose length depends on yaw and turbulence, and extended the Gaussian model to yawed "
          "wakes. They also documented the formation of a counter-rotating vortex pair in the wake cross-section "
          "under strong yaw and a vertical displacement of the wake centre. These features change the shape of the "
          "wake from circular to kidney-shaped.")
    doc.p("Howland et al. {R:howland2016} studied a non-rotating porous disk in yaw in uniform inflow, both in the "
          "wind tunnel and in large-eddy simulations with actuator disk and actuator line models. They showed that "
          "a porous disk produces realistic wake deflections and identified the curled wake: the lateral force "
          "sheds streamwise vorticity at the top and bottom edges of the disk, a counter-rotating vortex pair that "
          "advects the wake laterally and deforms it. Shapiro et al. {R:shapiro2018} derived the spanwise distribution "
          "of shed vorticity from lifting-line theory and found an elliptic distribution, which leads to a simple "
          "expression for the initial lateral velocity. Martínez-Tossas et al. {R:martinez2019} built on these "
          "findings a control-oriented curled-wake model that solves a simplified form of the Navier–Stokes "
          "equations, and compared it with large-eddy simulations in uniform inflow and in a neutral atmospheric "
          "boundary layer. Wind tunnel experiments by Bartl et al. {R:bartl2018} showed that inflow shear and "
          "turbulence make the curled wake asymmetric and change the deflection.")
    doc.p("King et al. {R:king2021} incorporated the effect of these vortices into the Gaussian framework of FLORIS "
          "as the Gauss-curl hybrid (GCH) model. It accounts for two secondary effects of wake steering: yaw-added "
          "recovery, in which the vortices enhance the mixing and accelerate the recovery of the deflected wake, "
          "and secondary steering, in which the vortices shed by a yawed upstream turbine deflect the wake of an "
          "aligned downstream turbine. The model was validated against large-eddy simulations of arrays with two "
          "to 38 turbines. The GCH model is the default in FLORIS and is the reference model of this work.")
    doc.h2("2.4  Wake steering in practice")
    doc.p("Fleming et al. {R:fleming2014} compared wake redirection by yaw, by rotor tilt and by individual pitch "
          "control in large-eddy simulations with the SOWFA code and found yaw to be the most practical. Gebraad et "
          "al. {R:gebraad2016} developed the parametric FLORIS model and used it to optimise the yaw angles of a "
          "small wind farm, with the optimised settings confirmed in LES. The first field campaigns followed. "
          "Fleming et al. {R:fleming2019} implemented a schedule of yaw offsets on two closely spaced turbines of a "
          "commercial onshore farm and found an increase of the combined energy in line with the model "
          "predictions. Howland et al. {R:howland2019} optimised yaw angles with an analytic gradient method for a "
          "six-turbine array in Alberta and measured statistically significant power increases of 7–13 % for "
          "wind speeds near the site average in the selected wind directions, and 28–47 % at low wind speeds. "
          "Doekemeijer et al. {R:doekemeijer2021} tested open-loop wake steering on three-turbine arrays at an "
          "onshore farm in complex terrain in Italy and concluded that wake steering does not yet lead to "
          "consistent gains, because of model errors, wind direction variability and measurement uncertainty. "
          "Simley et al. {R:simley2021} analysed the wind-speed dependence of the gain at a commercial plant. "
          "Meyers et al. {R:meyers2022} review these experiences and identify better flow models, uncertainty and "
          "the interaction with the atmosphere as the main open questions.")
    doc.h2("2.5  CFD of wind turbine wakes")
    doc.h3("2.5.1  Rotor models")
    doc.p("Resolving the blades of a utility-scale rotor in a wind farm simulation is far too expensive. The rotor "
          "is therefore represented by body forces {R:sanderse2011, mikkelsen2003}. The actuator disk spreads the "
          "rotor thrust (and optionally the torque) over a disk; in its simplest form the thrust is uniform and "
          "derived from momentum theory. The actuator line represents each blade by a rotating line of forces "
          "computed from airfoil data {R:sorensen2002} and resolves tip vortices and the rotation of the wake, at "
          "the price of time-accurate simulation with fine resolution. For the time-averaged wake a few diameters "
          "downstream, the actuator disk without rotation gives results close to the actuator line "
          "{R:howland2016, martinez2019}.")
    doc.p("A practical difficulty of the actuator disk is the reference velocity of the thrust. Momentum theory "
          "refers C_T to the undisturbed upstream velocity, which is not defined for a turbine in a wake or in "
          "yaw. Calaf et al. {R:calaf2010} therefore formulated the thrust with the velocity averaged over the disk "
          "itself and the disk-based coefficient C_T′ = C_T/(1 − a)², which is now standard in wind farm LES. "
          "Shapiro et al. {R:shapiro2019} showed that when the disk force is filtered over a few grid cells, the "
          "disk velocity is over-predicted and the power over-estimated by 10 % or more unless a correction is "
          "applied, and derived the correction from a vortex cylinder model. In the present work the same issue is "
          "handled by calibrating C_T′ on each mesh (Section 4.5).")
    doc.h3("2.5.2  RANS and LES")
    doc.p("Large-eddy simulation resolves the energetic turbulent eddies and is the reference method for wake "
          "research {R:churchfield2012, porteagel2020}, but a converged mean wake requires simulated times of the "
          "order of an hour of real flow and large computing resources. RANS solves for the mean flow only and "
          "models all turbulence; a steady wake simulation costs minutes to hours on a workstation. It is however "
          "known that standard two-equation models over-predict the turbulence in the wake shear layer and "
          "therefore the wake recovery, especially in the near wake. Van der Laan et al. {R:vanderlaan2015, "
          "vanderlaan2015b} introduced the k-ε-fP model, in which the eddy-viscosity coefficient is reduced in "
          "regions of strong velocity gradients, and obtained much better agreement with LES for single and double "
          "wakes. Such modified models are not available in standard OpenFOAM; here the standard k-ω SST model is "
          "used and its behaviour is documented and calibrated.")
    doc.h3("2.5.3  Inflow turbulence and the atmospheric boundary layer")
    doc.p("Two-equation models have a property that is easily overlooked: in uniform flow without shear, the "
          "turbulence specified at the inlet decays with distance, because the dissipation is not balanced by "
          "production. Spalart and Rumsey {R:spalart2007} analysed this decay, distinguished inflow from ambient "
          "values, and showed that source terms can sustain the ambient turbulence. OpenFOAM's implementation of "
          "the k-ω SST model offers such sources as the decay control option, which is used in phase B1.")
    doc.p("In the atmospheric surface layer, by contrast, turbulence is produced by the shear of the wind profile "
          "over the rough ground. Richards and Hoxey {R:richards1993} derived inlet profiles of velocity, turbulent "
          "kinetic energy and dissipation that are an exact solution of the k-ε model for a horizontally "
          "homogeneous surface layer, together with matching wall functions; Hargreaves and Wright "
          "{R:hargreaves2007} showed how difficult it is to keep these profiles unchanged through an empty domain "
          "in commercial codes, and Richards and Norris {R:richards2011} extended the approach to other models. "
          "Hu et al. {R:hu2013} and Juretić and Kozmar {R:juretic2014} applied it to the k-ω SST model. Phase B2 of "
          "this work follows this approach.")
    doc.p("{T:lit} summarises the studies on yawed wakes and wake steering that are most relevant for this work, "
          "grouped by method.")
    doc.table([
        ["Study", "Method", "Rotor / inflow", "Main finding used here"],
        ["Medici & Alfredsson 2006 {R:medici2006}", "wind tunnel", "model turbine", "wake deflection by yaw"],
        ["Jiménez et al. 2010 {R:jimenez2010}", "LES, actuator disk", "uniform and ABL", "initial skew angle model"],
        ["Adaramola & Krogstad 2011 {R:adaramola2011}", "wind tunnel", "two model turbines", "yawing T1 raises total power"],
        ["Fleming et al. 2014 {R:fleming2014}", "LES (SOWFA)", "NREL 5 MW, ABL", "yaw is the most practical redirection"],
        ["Howland et al. 2016 {R:howland2016}", "wind tunnel + LES", "porous disk, uniform", "curled wake, vortex pair"],
        ["Bastankhah & Porté-Agel 2016 {R:bastankhah2016}", "PIV + theory", "model turbine, boundary layer", "Gaussian yawed-wake model"],
        ["Gebraad et al. 2016 {R:gebraad2016}", "LES + parametric model", "NREL 5 MW farm", "FLORIS, yaw optimisation"],
        ["Shapiro et al. 2018 {R:shapiro2018}", "lifting-line theory", "yawed rotor", "elliptic shed vorticity"],
        ["Bartl et al. 2018 {R:bartl2018}", "wind tunnel", "model turbine, shear/TI", "inflow alters curled wake"],
        ["Martínez-Tossas et al. 2019 {R:martinez2019}", "simplified NS + LES", "uniform and ABL", "curled-wake model"],
        ["Fleming et al. 2019 {R:fleming2019}", "field campaign", "two commercial turbines", "gain in line with models"],
        ["Howland et al. 2019 {R:howland2019}", "field campaign", "six-turbine array", "7–13 % at mean wind speeds"],
        ["King et al. 2021 {R:king2021}", "model + LES", "2–38 turbines", "GCH: secondary effects"],
        ["Doekemeijer et al. 2021 {R:doekemeijer2021}", "field campaign", "three-turbine arrays", "gains not yet consistent"],
    ], "Selected studies on yawed wakes and wake steering.", "lit", widths=[2900, 1800, 2000, 2370])
    doc.h2("2.6  Research gap and contribution")
    doc.p("Most published high-fidelity studies of wake steering use LES of older and smaller turbines (NREL "
          "5 MW, wind tunnel models). For the current generation of 15 MW offshore turbines, controller design "
          "relies almost entirely on engineering models such as FLORIS. A transparent, reproducible RANS study "
          "that compares the two for the IEA 15 MW reference turbine, documents every modelling choice and "
          "quantifies the influence of mesh, rotor representation and inflow model, is useful both as an "
          "independent check of the engineering model and as a starting point for faster CFD-based optimisation. "
          "The contributions of this work are:")
    doc.bullets([
        "an actuator-disk formulation for OpenFOAM with a smooth force kernel that represents yawed and aligned "
        "disks equally well, and a disk-velocity based thrust iteration that applies the same C_T′ to free, "
        "yawed and waked rotors;",
        "a verification of the method, including a three-mesh study and a demonstration that a stair-stepped "
        "disk of cells introduces errors of up to 15 % in the disk volume as the yaw angle changes;",
        "a systematic comparison of single and pair wakes for yaw angles of 0–30° with FLORIS, for uniform and "
        "for atmospheric boundary-layer inflow;",
        "an open repository with all scripts, results, animations and a ready-to-run Fluent set-up.",
    ])

    # ================================================================== 3
    doc.chapter("3  Theory")
    doc.h2("3.1  One-dimensional momentum theory")
    doc.p("Consider a stream tube through an ideal actuator disk of area A in a uniform flow of velocity U∞. The "
          "disk reduces the velocity at the rotor to U_d = U∞(1 − a), where a is the axial induction factor, and "
          "far downstream to U∞(1 − 2a). Conservation of mass and momentum and Bernoulli's equation upstream and "
          "downstream of the disk give the thrust and power {R:burton2011, glauert1935}:")
    doc.eq("T = ½ ρ A U∞² C_T,   C_T = 4a(1 − a)", "ct")
    doc.eq("P = ½ ρ A U∞³ C_P,   C_P = 4a(1 − a)²", "cp")
    doc.p("The power coefficient has its maximum C_P = 16/27 at a = 1/3, the Betz limit {R:betz1920}. For the "
          f"IEA 15 MW turbine at 8 m/s, C_T = 0.778 corresponds to a = {a0:.3f}. {{F:mom}} shows both curves "
          "and the operating point.")
    doc.p("Because U_d = U∞(1 − a), the thrust can equally be written with the disk velocity:")
    doc.eq("T = ½ ρ A C_T′ U_d²,   C_T′ = C_T/(1 − a)² = 4a/(1 − a)", "ctp")
    doc.eq("P = ½ ρ A C_P′ U_d³,   C_P′ = C_P/(1 − a)³", "cpp")
    doc.p(f"For C_T = 0.778, C_T′ = {0.778 / (1 - a0) ** 2:.3f}. The advantage of {{E:ctp}} is that U_d is a "
          "local quantity that can be evaluated in a simulation for any turbine, whether it stands in free flow, "
          "in a wake or in yaw, whereas U∞ is undefined in the latter two cases {R:calaf2010}. If C_T′ is kept "
          "constant, the turbine responds to a reduced inflow with the same induction as in free flow, which "
          "corresponds to operation at constant tip-speed ratio and blade pitch, as in region 2 of the power "
          "curve.")
    doc.fig("report_momentum_theory.png", "Momentum theory: thrust and power coefficients versus induction factor "
            "(left) and the disk-based thrust coefficient (right), with the operating point of the IEA 15 MW "
            "turbine at 8 m/s and the values of C_T′ calibrated on the three meshes of this work.", "mom")
    doc.h2("3.2  The yawed actuator disk")
    doc.p("For a disk with unit normal n = (cos γ, sin γ, 0) in a flow along x, only the velocity component normal "
          "to the disk contributes to the thrust, which acts along n. With the normal velocity averaged over the "
          "disk, U_n = ⟨U·n⟩, the force on the fluid is")
    doc.eq("F = −½ ρ A C_T′ U_n² n", "force")
    doc.p("and has a lateral component −T sin γ that deflects the wake. If the induction is assumed to be "
          "unchanged by yaw, U_n ≈ U∞(1 − a) cos γ, so that T ∝ cos²γ and P ∝ cos³γ. Measurements and simulations "
          "show smaller power losses than cos³γ, with exponents typically between about 1.4 and 2, because the "
          "induction of a yawed rotor is reduced and the flow through the disk is not one-dimensional "
          "{R:bastankhah2016, howland2016}. FLORIS models the power of a yawed turbine as P(γ) = P(0) cos^p(γ) with "
          "p = 1.88 for the IEA 15 MW turbine. In the present simulations p is not prescribed: P ∝ U_n³ follows "
          "from the computed normal velocity, so that the effective exponent is a result.")
    doc.p("Several estimates of the initial wake deflection exist. Jiménez et al. {R:jimenez2010} give the initial "
          "skew angle ξ ≈ ½ C_T cos²γ sin γ, Bastankhah and Porté-Agel {R:bastankhah2016} the expression quoted in "
          "Section 2.3. For C_T = 0.778 and γ = 20° they give 0.12 and 0.05 rad, which illustrates the uncertainty "
          "of the near-wake models on which the far-wake deflection is built.")
    doc.h2("3.3  Reynolds-averaged Navier–Stokes equations")
    doc.p("The atmospheric flow around the turbines is incompressible at the speeds considered. The time-averaged "
          "continuity and momentum equations for the mean velocity U_i and the kinematic pressure p are")
    doc.eq("∂U_i/∂x_i = 0", "cont")
    doc.eq("∂(U_j U_i)/∂x_j = −∂p/∂x_i + ∂/∂x_j [ (ν + ν_t)(∂U_i/∂x_j + ∂U_j/∂x_i) ] + f_i", "mom")
    doc.p("where the Reynolds stresses are modelled with the Boussinesq hypothesis and the eddy viscosity ν_t, and "
          "f_i is the body force of the actuator disks per unit mass. The Reynolds number based on the rotor "
          "diameter is of order 10⁸, so that the molecular viscosity is negligible away from walls.")
    doc.h2("3.4  The k-ω SST turbulence model")
    doc.p("The shear stress transport model of Menter {R:menter1994} combines the k-ω model near walls with the k-ε "
          "model in the free stream through a blending function F₁. Transport equations are solved for the "
          "turbulent kinetic energy k and the specific dissipation rate ω:")
    doc.eq("∂(U_j k)/∂x_j = P̃_k − β* k ω + ∂/∂x_j [ (ν + σ_k ν_t) ∂k/∂x_j ]", "k")
    doc.eq("∂(U_j ω)/∂x_j = (γ/ν_t) P_k − β ω² + ∂/∂x_j [ (ν + σ_ω ν_t) ∂ω/∂x_j ] + 2(1 − F₁) σ_ω2 (1/ω) ∂k/∂x_j ∂ω/∂x_j", "w")
    doc.eq("ν_t = a₁ k / max(a₁ ω, S F₂)", "nut")
    doc.p("with the production P_k = ν_t S², its limited form P̃_k = min(P_k, 10 β* k ω), the strain rate magnitude "
          "S and the standard constants (β* = 0.09, a₁ = 0.31). In uniform flow without shear, P_k = 0 and the "
          "equations reduce to dk/dt = −β* k ω and dω/dt = −β ω², so the inflow turbulence decays. The decay control "
          "option adds the sources β* k∞ ω∞ and β ω∞² to the right-hand sides, which exactly balance the decay of "
          "the ambient values k∞ and ω∞ {R:spalart2007}. The ambient values follow from the turbulence intensity "
          "and a length scale ℓ:")
    doc.eq("k∞ = 1.5 (TI U∞)²,   ω∞ = √k∞ / (C_μ^¼ ℓ)", "amb")
    doc.p("The ambient eddy viscosity is ν_t,∞ = k∞/ω∞ = C_μ^¼ √k∞ ℓ. While the turbulence intensity is a measured "
          "quantity, the length scale is not uniquely defined for uniform inflow; its value controls the wake "
          "recovery and is the single calibrated parameter of phase B1 (Section 5.4).")
    doc.h2("3.5  The engineering reference model")
    doc.p("In the Gaussian model {R:bastankhah2014, bastankhah2016} the normalised velocity deficit in the far wake "
          "of a single turbine is")
    doc.eq("ΔU/U∞ = C(x) exp( −(y − δ)²/(2σ_y²) − z²/(2σ_z²) )", "gauss")
    doc.p("with the wake widths σ_y, σ_z growing linearly with downstream distance at a rate proportional to the "
          "local turbulence intensity, the maximum deficit C(x) obtained from momentum conservation, and the "
          "lateral deflection δ(x) integrated from the initial skew angle. The GCH model of King et al. "
          "{R:king2021} adds the transverse velocities induced by the shed vortices, which produce yaw-added "
          "recovery and secondary steering. In this work FLORIS 4.7 is used with its default GCH configuration, "
          "the IEA 15 MW turbine definition distributed with FLORIS (D = 242.24 m, hub height 150 m, C_T(8 m/s) "
          f"= {fl['ct_single']:.3f}, P(8 m/s) = {fl['power_single_MW']:.2f} MW, cosine-loss exponent 1.88), no wind "
          "shear and veer in phase B1, a power-law shear in phase B2, and a turbulence intensity of 6 %.")

    # ================================================================== 4
    doc.chapter("4  Numerical method")
    doc.h2("4.1  Overview of the workflow")
    doc.p("The workflow consists of Python scripts that generate OpenFOAM cases, run the solver and post-process "
          "the results; all of them are part of the repository. The main steps are:")
    doc.numbered([
        "generation of a structured hexahedral mesh with the OpenFOAM utility blockMesh from a dictionary written "
        "by the Python module case.py;",
        "computation of the force kernel of every disk on the cell centres and distribution of the thrust over "
        "the cells (Section 4.4);",
        "solution of the steady RANS equations with simpleFoam for a fixed set of disk forces;",
        "evaluation of the disk velocities, update of the thrust and repetition of steps 2–4 until the thrust "
        "is converged (Section 4.5);",
        "post-processing: hub-height planes, profiles, wake centres, rotor-averaged velocities and power.",
    ], instance=2)
    doc.p("All quantities are non-dimensional with the rotor diameter D and the hub-height wind speed U∞; "
          "dimensional results are obtained with D = 242.24 m and U∞ = 8 m/s.")
    doc.h2("4.2  Computational domain and boundary conditions (phase B1)")
    doc.p("The domain extends from x = −5 D to 20 D in the flow direction and from y = −4 D to 4 D laterally "
          "({F:domain}). The first turbine is at the origin, the second turbine of the pair at x = 7 D. Since "
          "uniform inflow without shear has no preferred vertical direction, the flow is symmetric about the "
          "horizontal plane through the hubs, also for a yawed rotor, which is rotated about the vertical axis. "
          "Only the upper half, 0 ≤ z ≤ 3 D, is computed, with a symmetry plane at z = 0. This halves the cost "
          "without any loss of accuracy for the symmetric problem; the price is that the rotor is cut in half and "
          "that effects which break the symmetry (shear, ground, wake rotation) are excluded, which is the purpose "
          "of phase B2.")
    doc.p("At the inlet the velocity U = (1, 0, 0) and the turbulence values k∞ and ω∞ are prescribed. The outlet "
          "has a fixed pressure p = 0 and an inlet–outlet condition for the other variables, which acts as a zero "
          "gradient for outflow and prevents spurious inflow. The lateral and top boundaries are slip walls. The "
          "blockage ratio of the half rotor (π/8) to the half cross-section (8 D × 3 D) is 1.6 %.")
    doc.fig("report_domain.png", "Computational domain of phase B1 (top view and side view) with the boundary "
            "conditions, the uniform mesh core and the positions of the two rotors.", "domain")
    doc.h2("4.3  Mesh")
    doc.p("The mesh consists of one structured hexahedral block. A core region −1 ≤ x ≤ 16, |y| ≤ 1.5, 0 ≤ z ≤ 1 "
          "(in D) contains cubic cells of edge length h and encloses both rotors, their wakes up to 9 D behind the "
          "second turbine and the deflection of the wake. Outside the core the cells grow geometrically with a ratio "
          "of 1.15 towards the boundaries. The number of cells and the expansion ratio of each outer segment are "
          "computed so that the first outer cell has the size h, which avoids jumps in cell size; the grading is "
          "passed to blockMesh as a multi-section grading of the single block. Three meshes with h = D/8, D/12 and "
          "D/16 (30, 20 and 15 m) were generated ({T:meshes}, {F:meshviews}). Because the block is structured, cell "
          "centres and volumes are known analytically, which makes the force kernel and the post-processing "
          "straightforward and fast.")
    m = d["mesh"]
    doc.table([["Mesh", "h / D", "h [m]", "Cells", "Cells across the rotor"],
               ["D/8", "0.125", "30.3", f"{int(m.cells[0]):,}", "8"],
               ["D/12", "0.0833", "20.2", f"{int(m.cells[1]):,}", "12"],
               ["D/16", "0.0625", "15.1", f"{int(m.cells[2]):,}", "16"]],
              "Meshes of phase B1 (half domain).", "meshes")
    doc.fig("report_mesh_views.png", "Mesh D/8: hub-height plane with the two rotors (left) and cross-section at "
            "the first rotor (right). Every grid line is shown.", "meshviews")
    doc.h2("4.4  Actuator disk with a smooth force kernel")
    doc.p("The thrust of each disk must be distributed over the cells. The obvious choice, selecting all cells whose "
          "centres lie inside a thin cylinder and applying a uniform force density, works for an aligned disk but "
          "fails for a yawed one: on a Cartesian mesh the set of selected cells changes in discrete steps as the "
          "disk is rotated. On mesh D/8 with a disk thickness of 2h, the volume of the selected cells varies between "
          f"{100 * d['figs']['kernel']['stair_range'][0]:.0f} % and {100 * d['figs']['kernel']['stair_range'][1]:.0f} % "
          "of its value at 0° for yaw angles between 0° and 30° ({F:kernel}). Since the disk velocity is averaged "
          "over the same cells, the thrust and power of a yawed turbine then depend on the arbitrary staircase "
          "rather than on the physics. In an early version of this work this produced a non-monotonic power curve "
          "versus yaw angle; the finding motivated the kernel formulation used throughout.")
    doc.p("The force is instead distributed with a smooth kernel, similar to the filtered disks of LES "
          "{R:calaf2010, shapiro2019}. For a cell centre at axial distance s from the disk plane and radial distance r "
          "from the disk axis, the weight is")
    doc.eq("w = exp( −(s/σ)² ) · ½ [ 1 − tanh( (r − R)/δ ) ]", "kernel")
    doc.p("with R = D/2, σ = h and δ = h/2. Cells with w < 10⁻³ are ignored. The force density in cell i is "
          "f_i = T w_i / Σ_j w_j V_j, so that the total force equals the thrust exactly. The integral of the "
          f"kernel varies by less than {100 * (d['figs']['kernel']['kernel_range'][1] - d['figs']['kernel']['kernel_range'][0]):.2f} % "
          "between 0° and 30° ({F:kernel}). The disk velocity is the kernel-weighted average")
    doc.eq("U_n = Σ_i w_i V_i (U_i · n) / Σ_i w_i V_i", "un")
    doc.p("OpenFOAM's built-in actuator-disk source of the version used (v1912) applies the force only in the axial "
          "direction of the disk component by component and therefore produces no lateral force for a yawed "
          "disk; it could not be used. Coded sources require a compiler environment that was not available. The "
          "kernel was therefore implemented with the standard vectorSemiImplicitSource option: the cells of each "
          "disk are sorted into twelve groups of similar weight, and each group receives its share of the force "
          "through one source entry that selects its cells by their centre points. The force density follows "
          "the kernel to within the bin width of 1/12 of the maximum weight.")
    doc.fig("report_kernel.png", "Force kernel on mesh D/8 at hub height for yaw 0° and 30° (left, centre) and the "
            "volume of the disk representation versus yaw angle (right): a stair-stepped cylinder of cells changes "
            "by up to 15 %, the smooth kernel by less than 0.2 %.", "kernel")
    doc.h2("4.5  Thrust iteration and calibration of C_T′")
    doc.p("The thrust of each disk depends on its velocity, which depends on the thrust of all disks. The coupled "
          "problem is solved by an outer iteration around the steady solver:")
    doc.code([
        "T_i  <- 1/2 C_T' A (1-a)^2               initial guess, 0.75 of it for waked rotors",
        "repeat",
        "    write the force kernels with the current T_i",
        "    run simpleFoam: 500 iterations (first step) or 150 iterations",
        "    U_n,i <- kernel-weighted normal velocity of disk i",
        "    T_i,new <- 1/2 C_T' A U_n,i^2",
        "    change <- max_i |T_i,new - T_i| / T_i",
        "    T_i <- T_i + 0.6 (T_i,new - T_i)          under-relaxation",
        "until change < 2e-3 (at least four steps)",
    ])
    doc.p("Here A = π/8 is the area of the half rotor in the half domain. The thrust typically converges in four "
          "outer steps (Section 5.1). Power is evaluated from P ∝ U_n³ ({E:cpp}) and scaled with the FLORIS power of "
          f"the free turbine, {fl['power_single_MW']:.2f} MW, so that both models give the same power for the free "
          "unyawed turbine and all comparisons concern the changes caused by wakes and yaw.")
    doc.p("Because the force is spread over several cells, the disk-averaged velocity is higher than in ideal "
          "momentum theory, and using the ideal C_T′ would give too high a thrust {R:shapiro2019}. Instead of an "
          "analytical correction, C_T′ is calibrated on each mesh: a single unyawed turbine is computed with the "
          "thrust prescribed from the free-stream velocity, T = ½ A C_T U∞² with C_T = 0.778, and C_T′ is "
          "obtained from the resulting disk velocity, C_T′ = 2T/(A U_n²). This value is then used for all yawed and "
          "waked rotors on the same mesh. By construction, the free unyawed turbine has exactly the thrust of the "
          "IEA 15 MW turbine; for all other cases the thrust follows from the computed disk velocity.")
    doc.h2("4.6  Solver settings")
    doc.p("The steady incompressible solver simpleFoam of OpenFOAM v1912 is used with the SIMPLEC algorithm "
          "{R:patankar1972} (consistent formulation), under-relaxation of 0.85 for velocity and 0.7 for k and ω, "
          "and no relaxation of the pressure. Convection of momentum is discretised with the bounded linear-upwind "
          "scheme (second order) with a cell-limited gradient, convection of k and ω with the first-order upwind "
          "scheme, and diffusion with central differences. The pressure equation is solved with the geometric–"
          "algebraic multigrid solver (GAMG), the other equations with a symmetric Gauss–Seidel smoother. The "
          "molecular viscosity corresponds to Re = 10⁵, which is irrelevant in the absence of walls since ν_t ≫ ν. "
          "The complete dictionaries are listed in Appendix B.")
    doc.h2("4.7  Post-processing")
    doc.p("Velocities at hub height are taken from the first cell layer above the symmetry plane (z = h/2); "
          "lateral profiles are interpolated linearly in x. The wake centre y_c at a given x is defined as the "
          "deficit-weighted mean, y_c = ∫ y (1 − u) dy / ∫ (1 − u) dy, over the whole width of the domain, and the "
          "same definition is applied to the FLORIS hub-height planes. Rotor-averaged velocities are computed over "
          "a (half) disk of diameter D centred on the rotor axis. All post-processing is in the scripts "
          "analyse.py, report_figures.py and animate.py.")
    doc.h2("4.8  Set-up for Ansys Fluent")
    doc.p("To allow an independent cross-check with a commercial solver, the D/8 mesh is exported to the Fluent "
          "format with the OpenFOAM utility foamMeshToFluent and accompanied by a journal and a step-by-step GUI "
          "description (Appendix C). The thrust is applied as a momentum source in a cell zone that Fluent "
          "separates from the fluid zone with a cylindrical cell register; the ambient turbulence is sustained by "
          "constant source terms in the k and ω equations that are equivalent to OpenFOAM's decay control. The "
          "Fluent set-up uses a uniform force density, which is the standard approach without user-defined "
          "functions; for the unyawed disk it applies the same total thrust. These files were generated but could "
          "not be run within this work, because Fluent was not available.")
