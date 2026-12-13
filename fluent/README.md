# Running the actuator-disk case in Ansys Fluent

The OpenFOAM results in this repository can be cross-checked in Ansys Fluent (for example with the free
Ansys Student licence on a Windows PC; the D/8 mesh has 121k cells, well within its size limit).
Everything needed is in this folder:

| File | Content |
|---|---|
| `wake_h8.msh.gz` | the same structured mesh as the OpenFOAM D/8 runs (coordinates in rotor diameters) |
| `wake_setup.jou` | journal: scaling, SST model, boundary conditions, disk cell zone, solution |
| `setup_values_h8.json` | all numbers used below |

One difference is deliberate: in OpenFOAM the thrust is spread with a smooth kernel (Gaussian across
the disk, smoothed edge), while the Fluent set-up uses a uniform source in a cylinder of cells, which
is the standard Fluent approach without user-defined functions. For the unyawed disk both give the
same total thrust; small differences in the near wake are expected.

The journal was generated from the OpenFOAM set-up but could not be run here, because Fluent is not
available in this environment. Text-interface prompts change between Fluent versions; if a journal
line stops, set the same quantities with the GUI steps below.

## Set-up (GUI)

1. **File > Read > Mesh**: `wake_h8.msh.gz`. **Domain > Mesh > Scale**: factor 242.24 in x, y and z
   (the mesh is written in rotor diameters).
2. **Models > Viscous**: k-omega SST.
3. **Materials > air**: density 1.225 kg/m³, viscosity 1.7894e-5 kg/(m s).
4. **Boundary conditions**
   - `inlet`: velocity inlet, 8 m/s normal to the boundary, turbulence intensity 6 %, length scale 16.96 m
   - `outlet`: pressure outlet, gauge pressure 0
   - `sides`: symmetry (free slip)
   - `hubPlane`: symmetry (the plane through the hub; only the upper half of the rotor is modelled)
5. **Actuator disk zone**: *Solution > Cell Registers > New > Region*, shape cylinder, axis from
   (-30.28, 0, 0) to (30.28, 0, 0) m, radius 121.12 m. Then *Domain > Zones > Separate > Cells by
   mark* on `fluid-1` with this register. The new zone holds 52 cells (1.444e6 m³).
6. **Cell zone conditions > disk zone > Source Terms**: X-momentum −0.4868 N/m³ (thrust of the half
   rotor 7.03e5 N, Ct = 0.778 at 8 m/s). For a yawed disk use the values from
   `export_fluent.py --yaw <angle>`, which also gives the Y-momentum source.
7. **Ambient turbulence** (the counterpart of OpenFOAM's `decayControl`): in **all** fluid zones add
   the source terms k: 2.412e-3 W/m³ and ω: 3.681e-4 kg/(m³ s²). Without them the inflow turbulence
   decays between the inlet and the rotor.
8. **Methods**: coupled or SIMPLE, second-order upwind for momentum, first-order for k and ω (as in
   OpenFOAM). Initialise from the inlet and iterate about 1500 iterations.

## What to compare

Hub-height velocity on the line y = 0 and lateral profiles at x/D = 3, 5, 7 and 10 against
`results/openfoam/single_yaw0_h8_centreline.csv` and the profiles in `results/openfoam/`.
