# Wake steering of the IEA 15 MW turbine

**OpenFOAM actuator-disk RANS simulations compared with the FLORIS engineering model, for uniform and atmospheric boundary-layer inflow**

[![tests](https://github.com/Matt1365/wake-steering-cfd/actions/workflows/tests.yml/badge.svg)](https://github.com/Matt1365/wake-steering-cfd/actions/workflows/tests.yml)
![OpenFOAM](https://img.shields.io/badge/OpenFOAM-v1912-blue)
![FLORIS](https://img.shields.io/badge/FLORIS-4.7-orange)
![License](https://img.shields.io/badge/license-MIT-green)

*Personal research project. Type: computational fluid dynamics and wind-farm flow control study.*

<p align="center">
  <img src="results/animations/yaw_sweep.gif" width="860" alt="Hub-height wake of two IEA 15 MW turbines while the upstream turbine is yawed from 0 to 30 degrees">
</p>

## Problem

In a wind farm the downstream turbines sit in the wakes of the upstream ones and lose a large part
of their power. **Wake steering** turns (yaws) an upstream rotor out of the wind on purpose: it loses
some power itself, but its wake is deflected sideways and the turbine behind it gains more. How much
depends on the wake deflection and recovery, which engineering models predict with calibrated
formulas. This project computes the same configuration with CFD and compares both.

Test case: two **IEA 15 MW** reference turbines (D = 242 m, hub height 150 m), 7 D apart, 8 m/s,
6 % turbulence intensity, uniform inflow.

## Key results

Two inflow models were compared: **B1** uniform inflow (isolates the yaw physics) and **B2** a neutral
atmospheric boundary layer over rough sea surface (log-law profile, same 8 m/s and 6 % TI at hub height).

| | FLORIS (Gauss-curl hybrid) | OpenFOAM B1 (uniform) | OpenFOAM B2 (ABL) |
|---|---|---|---|
| Power of the waked turbine at yaw 0° (P2 / P1) | 0.38 | 0.40 | 0.35 |
| Power loss of the yawed rotor, fitted cos^p(γ) | p = 1.88 (input) | p = 1.8–2.0 (computed) | p = 1.8–2.0 (computed) |
| Wake deflection at 7 D, γ = 20° | 0.52 D | 0.33 D | 0.23 D |
| **Best yaw angle** | **24°** | **25°** | **20°** |
| **Gain of total power** | **+6.1 %** (+6.2 % with shear) | **+5.2 %** | **+0.5 %** |

- With uniform inflow the CFD reproduces the optimum yaw angle and the power loss of the yawed rotor without
  any tuning to yawed flow; the RANS wake deflects less (55–75 % of FLORIS), so the gain at small yaw angles is smaller.
- With the boundary layer the yawed wake becomes **tilted**: its upper part is deflected, its lower part is held
  near the rotor axis by the ground. The gain nearly vanishes.
- A sensitivity run shows why: the surface-layer eddy viscosity at hub height is 3.6 times the B1 value and
  diffuses the lateral momentum of the wake (deflection 0.20 D with the same eddy viscosity in uniform inflow).
  **RANS predictions of wake steering are highly sensitive to the ambient turbulence model.**
- Verification: thrust iteration converged to 10⁻⁴; mesh study 121k–674k cells changes the rotor-averaged wake
  velocity at 7 D by 0.8 % and the steering gain by 0.3 points; ABL profiles stay unchanged through the empty domain
  within 0.1 %.

<p align="center">
  <img src="results/figures/pair_power.png" width="860" alt="Turbine power and total power gain versus yaw angle">
</p>

## Animations

| | |
|---|---|
| <img src="results/animations/wake_cross_sections.gif" width="430"><br>**Uniform inflow (B1):** cross-sections of the unyawed and the 30° yawed wake; the side force drives a lateral flow that pushes the wake aside | <img src="results/animations/wake_cross_sections_abl.gif" width="430"><br>**Boundary layer (B2):** the same flight down the wake above rough ground; the yawed wake becomes tilted |
| <img src="results/figures/b2_pair_power.png" width="430"><br>**Both phases against FLORIS:** power of the downstream turbine and wake-steering gain | <img src="results/figures/b2_cross_sections.png" width="430"><br>**ABL cross-sections:** velocity deficit at 2–11 D for 0° and 30° yaw |

In the yaw animation, frames between the computed yaw angles (0, 10, 20, 25, 30°) are linear blends of
the neighbouring converged solutions; the cross-section animation shows computed planes only.

## Scientific report

A thesis-style report (≈55 pages: literature review, theory, method, verification, results of both phases,
discussion, 50 references, appendices) is in [`report/wake_steering_iea15mw_report.docx`](report/wake_steering_iea15mw_report.docx).
Animations play in Word for Microsoft 365.

## Method

- **Mesh:** structured hexahedral block (`src/wsc/case.py`), uniform core of cell size h around both
  rotors and wakes, geometric growth outside; domain −5 D … 20 D, ±4 D, 0 … 3 D. The flow without
  shear is symmetric about the horizontal plane through the hubs, also for a yawed rotor, so only the
  upper half is computed (symmetry plane at hub height).
- **Solver:** OpenFOAM `simpleFoam`, k-ω SST with ambient-turbulence decay control (the inflow
  turbulence reaches the rotor unchanged).
- **Actuator disk** (`src/wsc/disk.py`): the thrust T = ½ Ct′ A ⟨U·n⟩² follows from the velocity
  normal to the disk, averaged over the disk itself, so the same Ct′ holds for a yawed rotor and for a
  rotor in a wake. The force is spread with a smooth kernel (Gaussian across the disk, smoothed edge);
  a stair-stepped cylinder of cells gave a disk volume that changed by up to 15 % with the yaw angle.
  Disk velocity and thrust are iterated to convergence (outer loop around the steady solver).
- **Calibration:** Ct′ is set per mesh so that the free single rotor has Ct = 0.778 (IEA 15 MW at
  8 m/s). The ambient turbulence length scale ℓ = 0.07 D is chosen so that the rotor-averaged wake
  velocity at 7 D matches FLORIS (0.741 against 0.733).
- **Power:** P ∝ ⟨U·n⟩³, scaled to the FLORIS power of the free turbine (6.39 MW).
- **Reference:** FLORIS 4.7, Gauss velocity deficit with Gauss-curl-hybrid deflection, secondary
  steering and yaw-added recovery, same TI; no shear (B1) and power-law shear α = 0.10 (B2).
- **Phase B2 inflow:** Richards–Hoxey log-law profiles of U, k and ω (u* = 0.32 m/s, z₀ = 5.7 mm), rough-wall
  function at the ground, full-height domain 0 … 4 D (`src/wsc/abl.py`).

<p align="center">
  <img src="results/figures/calibration_length_scale.png" width="860" alt="Calibration of the ambient turbulence length scale">
  <img src="results/figures/mesh_study.png" width="860" alt="Mesh study">
  <img src="results/figures/deflection.png" width="520" alt="Wake deflection">
</p>

## Ansys Fluent

The folder [`fluent/`](fluent/) contains the D/8 mesh in Fluent format, a journal and a step-by-step
set-up (same boundary conditions, thrust and ambient-turbulence sources) for a cross-check with Ansys
Fluent. These files have not been run in Fluent here.

## Reproduce

```bash
pip install -r requirements.txt
python scripts/floris_reference.py                        # FLORIS reference
export WSC_RUNS=$PWD/runs                                 # OpenFOAM v1912 sourced
python scripts/run_case.py --name cal_h8_L07 --h 0.125 --length 0.07 --fixed-ct 0.778 --outer 2 --first 600
scripts/run_sweep.sh single 0.125 <Ct' from cal_h8_L07> h8
scripts/run_sweep.sh pair   0.125 <Ct' from cal_h8_L07> h8
scripts/run_b2.sh A & scripts/run_b2.sh B                  # phase B2 (ABL)
python scripts/analyse.py && python scripts/analyse_b2.py && python scripts/animate.py yaw sections sections_abl
python scripts/export_fluent.py --h 0.125
pytest -q
```

`scripts/run_all.sh A` and `B` run the complete set (calibration, mesh study, sweeps) on two cores.

## Limitations

Steady RANS with an isotropic eddy-viscosity model and an actuator disk without rotation: the
counter-rotating vortex pair that curls a yawed wake is weak, which is one reason for the smaller
deflection. No LES or measurements of this configuration were available. In B1 the ambient length
scale is calibrated against FLORIS, so the single-wake recovery is not an independent result; the yaw
dependence is. Neutral stratification and no veer in B2.

## Data and licence

Code: MIT, © 2026 Mahdi Asqarian. Turbine data: IEA-15-240-RWT as distributed with FLORIS
(Gaertner et al., NREL/TP-5000-75698, 2020). FLORIS: NREL, Apache-2.0.
