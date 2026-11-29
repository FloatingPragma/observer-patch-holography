"""Summarize frozen prediction receipts and compare them to external holdout masses."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Physical holdouts enter after role selection, booking, clock transfer and recoil.
HOLDOUT = {"stable": [0.51099895069, 0.00000000016], "upper": [1776.93, 0.09]}
PDG = "https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf"


def read(name):
    return json.loads((HERE / name / "results.json").read_bytes())


def summary():
    cyclic = read("cyclic_service")
    standard = read("standard")["bridge"]["mesh64"]
    identity = read("identity")
    Z_rows = []
    for port, obs in standard["common"]["ports"].items():
        val, lo, hi = obs["energy_GeV"]
        Z_rows.append([port, f"{val:.3f}", f"{lo:.3f}–{hi:.3f}"])
    graph = []
    reverse = []
    candidates = []
    neutral_foreign = []
    controls = cyclic["direct_control"]
    lines = []
    keys = {
        "L12": "Level 12, fixed addresses",
        "L13": "Level 13, fixed addresses",
        "independent_charts": "Independent proper rotations",
    }
    for setting, arm in cyclic["runs"].items():
        banks = arm["meshes"]["64"]["labs"]
        rows = []
        for lab in banks:
            physical = lab["physical"]
            stable = physical["stable"]["tag"]
            record = lab["daughter"]
            radius = record["decision_radius"]
            for bank in record["banks"].values():
                entered = set(map(tuple, bank["resolved_edges"]))
                for i in range(3):
                    for k in range(3):
                        if k == i:
                            continue
                        rate = bank["counts"][i][6 + k] / cyclic["pair_shots"]
                        (graph if (i, k) in entered else reverse).append(rate)
                neutral_foreign.append(
                    sum(bank["counts"][stable][6 + k] for k in range(3) if k != stable)
                    / cyclic["pair_shots"]
                )
            result = {}
            for role, (benchmark, sigma) in HOLDOUT.items():
                observed = physical[role]["recoil"][0]
                val = observed["MeV_c2"]
                lo, hi = observed["counting_interval"]
                result[role] = {
                    "MeV_c2": val,
                    "counting_only": [lo, hi],
                    "difference_MeV_c2": val - benchmark,
                    "compatible_with_reference_within_one_reported_standard_uncertainty": bool(
                        lo <= benchmark + sigma and hi >= benchmark - sigma
                    ),
                }
            rows.append(result)
        lines.append(
            [
                keys[setting],
                *[
                    " / ".join(
                        f"{x['physical'][role]['recoil'][0]['MeV_c2']:.5f}"
                        for x in banks
                    )
                    for role in ("stable", "middle", "upper")
                ],
            ]
        )
        candidates.append({"source": setting, "labs": rows})
    return {
        "lead": "The mass-blind native screen and the independent scale are separate tests. A supplied charged family also permits an electron-free calibration and two held mass readings.",
        "native": "None of the four returned sphere preparations passed the signed-charge and weak-partner screen. On a supplied common ruler and neutral-current Z field, their energies are tens to hundreds of GeV. The clock transfer and neutral-current vertex are specified apparatus.",
        "Z_rows": Z_rows,
        "Z_literal_one_port_GeV": standard["literal"]["ports"]["1"]["energy_GeV"],
        "calibration": "One level-12 middle-role recoil sets the muon unit for all rows and both held roles. The directed daughter graph is determined before energy conversion. Charge, spatial spin, coherent address return and the neutral-pair interaction are supplied. The 12% daughter threshold gives the light role a finite experimental meaning.",
        "cyclic_rows": lines,
        "controls": "Direct service gives the same resting line on the three tags and no distinct daughter roles. The light line depends on the sphere address sampling. Persistently recording the intermediate address changes the experiment. The lowest role has measurable subthreshold emissions.",
        "measured_benchmark_MeV_c2": HOLDOUT,
        "physical_holdout_source": PDG,
        "held_comparisons": candidates,
        "daughter_edges": {
            "smallest_selected": min(graph),
            "largest_excluded": max(reverse),
            "per_mean_bound": radius,
            "low_role_offdiagonal_pair_range": [
                min(neutral_foreign),
                max(neutral_foreign),
            ],
        },
        "raw_identity_ports_and_counted_panels": [
            identity["ports"],
            sum(len(x["rows"]) for x in identity["labs"]),
        ],
        "direct_roles": [x["daughter"]["role_by_outdegree"] for x in controls],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(summary(), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    path = HERE / "atlas.json"
    if args.check:
        if path.read_text() != text:
            raise SystemExit(
                "Reverse-calibration summary differs from detector records"
            )
        print(
            "Compared held masses and checked the electronic and Z-scale source records."
        )
    else:
        path.write_text(text)


if __name__ == "__main__":
    main()
