"""Build report/thesis.json for render_thesis.js from the chapter modules and the stored results."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from thesis_core import Doc, load  # noqa: E402
from thesis_refs import REFS  # noqa: E402
import thesis_part1  # noqa: E402
import thesis_part2  # noqa: E402
import thesis_appendix  # noqa: E402

RUNS = os.environ.get("WSC_RUNS", os.path.join(HERE, "..", "runs"))


def main():
    d = load()
    doc = Doc(REFS)
    thesis_part1.build(doc, d)
    thesis_part2.build(doc, d)
    try:
        import thesis_part3
        thesis_part3.build(doc, d)
    except ImportError:
        pass
    refs = doc.resolve()                              # numbers citations in order of appearance
    doc.chapter("References")
    doc.blocks.append({"type": "refs", "items": refs})
    tail = Doc(REFS)
    thesis_appendix.build(tail, d, RUNS)
    # appendix labels continue the numbering of the main text
    n_fig = len(doc.labels["F"])
    n_tab = len(doc.labels["T"])
    tail.labels["F"] = [None] * n_fig + tail.labels["F"]
    tail.labels["T"] = [None] * n_tab + tail.labels["T"]
    tail.resolve()
    doc.blocks += tail.blocks

    s = d["summary"]
    b2 = d["b2"]
    abstract = [
        "Wake steering, the intentional yaw misalignment of upstream wind turbines to deflect their wakes away from "
        "downstream turbines, is the most mature wind farm flow control strategy. Controllers are designed with fast "
        "engineering wake models such as FLORIS, whose accuracy for modern offshore turbines is rarely checked "
        "against independent flow simulations. This work develops a transparent Reynolds-averaged Navier–Stokes "
        "(RANS) workflow in OpenFOAM for the IEA 15 MW reference turbine (D = 242 m) and compares it with FLORIS "
        "(Gauss-curl hybrid model) for a single yawed rotor and for two turbines seven diameters apart at 8 m/s and "
        "6 % turbulence intensity.",
        "The rotors are represented by actuator disks whose thrust follows from the disk-averaged normal velocity "
        "(C_T′ formulation), so that free, yawed and waked rotors are treated consistently. A smooth force kernel "
        "replaces the usual stair-stepped cylinder of cells, whose volume was found to change by up to 15 % with "
        "the yaw angle. The k-ω SST model with ambient-turbulence decay control is used; C_T′ is calibrated per mesh "
        "and the ambient turbulence length scale (0.07 D) against the rotor-averaged single-wake velocity at 7 D. "
        "A three-mesh study (121k–674k cells) changes this velocity by 0.8 %.",
        f"For uniform inflow (phase B1) the CFD finds the optimum yaw angle of the pair at "
        f"{s['pair']['best_yaw_openfoam']}° with a gain of total power of {s['pair']['best_gain_openfoam']:+.1f} %, "
        f"against {s['pair']['best_yaw_floris']}° and {s['pair']['best_gain_floris']:+.1f} % in FLORIS. The power "
        "loss of the yawed rotor follows cos^p(γ) with p = 1.8–2.0, in agreement with the value of 1.88 used by FLORIS, "
        "and the waked turbine produces 40 % of the free turbine's power (FLORIS 38 %). The RANS wake, however, is "
        "deflected by only 55–75 % of the FLORIS deflection, which reduces the gain at small yaw angles.",
    ]
    if b2:
        p = b2["pair"]
        abstract.append(
            f"With a neutral atmospheric boundary-layer inflow over rough ground (phase B2; log-law profile with "
            f"the same 6 % hub-height turbulence intensity), the optimum is found at {p['best_yaw_b2']}° with "
            f"{p['best_gain_b2']:+.1f} %, against {p['best_yaw_floris_shear']}° and {p['best_gain_floris_shear']:+.1f} % "
            "in FLORIS with the equivalent power-law shear. The yawed wake becomes tilted, its lower part held near the "
            "rotor axis by the ground, and a sensitivity study shows that the higher ambient eddy viscosity of the "
            "surface layer reduces the deflection. RANS predictions of wake steering are therefore highly sensitive to "
            "the ambient turbulence model. A ready-to-run set-up for Ansys Fluent is provided for an independent "
            "cross-check.")
    content = {
        "kind": "Research report",
        "title": "Wake steering of the IEA 15 MW wind turbine",
        "subtitle": "Actuator-disk RANS simulations in OpenFOAM compared with the FLORIS engineering model, "
                    "for uniform and atmospheric boundary-layer inflow",
        "author": "Mahdi Asqarian",
        "location": "Bremen, Germany",
        "date": "December 2026",
        "running_head": "Wake steering of the IEA 15 MW wind turbine",
        "abstract": abstract,
        "keywords": "wake steering; yaw control; wind farm flow control; actuator disk; RANS; k-ω SST; OpenFOAM; "
                    "FLORIS; IEA 15 MW; atmospheric boundary layer",
        "nomenclature": [
            ["a", "axial induction factor"], ["A", "rotor area"], ["C_P, C_T", "power and thrust coefficient (free stream)"],
            ["C_P′, C_T′", "power and thrust coefficient referred to the disk velocity"], ["D", "rotor diameter, 242.24 m"],
            ["F", "body force of the actuator disk"], ["h", "cell size in the mesh core"], ["k", "turbulent kinetic energy"],
            ["ℓ", "ambient turbulence length scale"], ["n", "unit normal of the rotor disk"], ["p", "kinematic pressure; cosine-loss exponent"],
            ["P", "power"], ["T", "thrust"], ["TI", "turbulence intensity"], ["U∞, U_hub", "free-stream / hub-height wind speed"],
            ["U_n", "kernel-averaged velocity normal to the disk"], ["u*", "friction velocity"], ["w", "force kernel weight"],
            ["x, y, z", "streamwise, lateral and vertical coordinates (origin at the first rotor)"],
            ["y_c", "wake centre (deficit-weighted)"], ["z₀", "aerodynamic roughness length"], ["z_h", "hub height, 150 m"],
            ["α", "power-law shear exponent"], ["γ", "yaw angle"], ["κ", "von Kármán constant, 0.41"],
            ["ν, ν_t", "kinematic and eddy viscosity"], ["σ, δ", "kernel widths across the disk and at its edge"],
            ["ω", "specific dissipation rate"],
            ["ABL", "atmospheric boundary layer"], ["CFD", "computational fluid dynamics"], ["GCH", "Gauss-curl hybrid model"],
            ["LES", "large-eddy simulation"], ["RANS", "Reynolds-averaged Navier–Stokes"], ["SST", "shear stress transport"],
        ],
        "blocks": doc.blocks,
    }
    with open(os.path.join(HERE, "thesis.json"), "w") as f:
        json.dump(content, f, ensure_ascii=False, indent=0)
    nwords = sum(len(" ".join(b.get("text", "") if isinstance(b.get("text"), str) else "" for _ in [0]).split())
                 for b in doc.blocks) + sum(len(" ".join(b.get("items", [])).split()) for b in doc.blocks if b["type"] != "refs")
    print("blocks", len(doc.blocks), "figures", sum(b["type"] == "fig" for b in doc.blocks),
          "tables", sum(b["type"] == "table" for b in doc.blocks), "words ~", nwords)


if __name__ == "__main__":
    main()
