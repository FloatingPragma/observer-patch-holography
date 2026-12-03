"""Count family multiplicities of the measured coloured exterior fillings."""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "quark-family-visibility.json"
COLOUR = (0, 1, 2)
WEAK = (3, 4)


def weights(filling):
    """Two colour Cartans, twice weak axial weight and six times hypercharge."""
    red, green, blue, upper, lower = [int(i in filling) for i in range(5)]
    return (
        red - green,
        green - blue,
        upper - lower,
        2 * (red + green + blue) - 3 * (upper + lower),
    )


def root_components(fillings):
    # On an exterior basis a native Lie-algebra matrix unit replaces one index.
    # Its sign depends on order, but its coefficient has magnitude one.
    neighbors = {f: set() for f in fillings}
    for filling in fillings:
        occupied = set(filling)
        for block in (COLOUR, WEAK):
            for source in occupied.intersection(block):
                for target in set(block).difference(occupied):
                    moved = tuple(sorted((occupied - {source}) | {target}))
                    neighbors[filling].add(moved)
    unseen = set(fillings)
    components = []
    while unseen:
        start = min(unseen)
        remaining = [start]
        group = {start}
        while remaining:
            for other in neighbors[remaining.pop()] - group:
                group.add(other)
                remaining.append(other)
        unseen.difference_update(group)
        components.append(group)
    return components


def audit():
    charge = json.loads((HERE / "quark-channels.json").read_bytes())
    weak = json.loads((HERE / "weak-partners.json").read_bytes())
    fillings = {
        f
        for n in range(6)
        for f in combinations(range(5), n)
        if sum(i in COLOUR for i in f) in (1, 2)
    }
    assert len(fillings) == len({weights(f) for f in fillings}) == 24
    blocks = []
    for group in root_components(fillings):
        sectors = {
            (sum(i in COLOUR for i in f), sum(i in WEAK for i in f)) for f in group
        }
        ((a, b),) = sectors
        charge_counts = Counter(a - 3 * int(4 in f) for f in group)
        blocks.append(
            {
                "colours": a,
                "weak_stocks": b,
                "six_hypercharge": 2 * a - 3 * b,
                "dimension": len(group),
                "weights_by_three_charge": dict(sorted(charge_counts.items())),
            }
        )
    blocks.sort(key=lambda b: (b["colours"], b["weak_stocks"]))
    assert [b["dimension"] for b in blocks] == [3, 6, 3, 3, 6, 3]

    panels = []
    for q in charge["fixtures"]:
        (w,) = [
            r
            for r in weak["panels"]
            if r["board"] == q["board"] and r["birth"] == q["birth"]
        ]
        assert q["available_interior_ports"] == w["preparation_interior_ports"]
        enrolled = {tuple(r["occupied_labels"]): r for r in q["fillings"]}
        assert fillings <= enrolled.keys()
        hits = {"singlet": 0, "doublet": 0}
        for f in fillings:
            a = sum(i in COLOUR for i in f)
            rep = "doublet" if sum(i in WEAK for i in f) == 1 else "singlet"
            assert enrolled[f]["weak_rep"] == rep
            assert enrolled[f]["native_colour_triality"] == a
            assert abs(enrolled[f]["charge_expected"] - (a / 3 - int(4 in f))) < 1e-8
            mask = sum(1 << i for i in f)
            counts = w["charge_change_counts_by_mask_and_port"][mask]
            assert len(counts) == 12
            hits[rep] += sum(counts)
        assert hits["doublet"] > 0 and hits["singlet"] == 0
        panels.append(
            {
                "board": q["board"],
                "birth": q["birth"],
                "filled_preparations": 24,
                "pulse_settings_per_filling": 12,
                "charge_changes": hits,
                "shots_per_weak_sector": 12 * 12 * weak["shots_per_setting"],
            }
        )
    spectroscopy = json.loads((HERE / "quark-spectroscopy.json").read_bytes())
    geometry = spectroscopy["apparatus"]["formation"]
    (matched,) = [q for q in charge["fixtures"] if q["birth"] == geometry]
    four_arms = {}
    for name in ("up_singlet", "down_singlet", "up_doublet", "down_doublet"):
        arm = spectroscopy["panels"][name]
        weak_indices = tuple(arm["weak_labels"])
        candidate_rows = [
            f
            for f in matched["fillings"]
            if f["colour_sites"] == 2
            and tuple(i for i in f["occupied_labels"] if i in WEAK) == weak_indices
        ]
        assert len(candidate_rows) == 3
        assert all(
            f["charge_expected"] == arm["candidate_chart_charge_in_e"]
            for f in candidate_rows
        )
        four_arms[name] = {
            "weak_stocks": list(weak_indices),
            "colour_weights_in_charge_chart": 3,
            "whole_assembly_line": arm["K0_line"],
        }
    assert (
        four_arms["up_doublet"]["whole_assembly_line"]
        == four_arms["down_doublet"]["whole_assembly_line"]
    )
    assert (
        four_arms["up_singlet"]["whole_assembly_line"]
        != four_arms["down_singlet"]["whole_assembly_line"]
    )
    return {
        "scope": "Commissioned coloured exterior fillings of one native five-level cell on two authenticated charts.",
        "blocks": blocks,
        "distinct_joint_cartan_weights": 24,
        "commutant_dimension_on_all_coloured_fillings": len(blocks),
        "commutant_dimension_on_each_block": 1,
        "reason": "Distinct joint Cartan weights force a commuting label to be diagonal. Each nonzero colour or weak root matrix element equates its two diagonal values. The six connected components therefore each carry one scalar and one copy of the corresponding gauge representation.",
        "panels": panels,
        "spectroscopy_join": {
            "component": geometry["component_id"],
            "arms": four_arms,
            "meaning": "Every mass arm joins the held chart by authenticated geometry, two-colour candidate and exact weak filling before adding the spectator. In each arm its three source weights form one colour representation. The energy meter reads a newly prepared colour-neutral assembly and has no production or daughter tag that distinguishes generations.",
        },
        "observable_scope": "The archived prepared charge fillings and weak-pulse counts join on the same board, source geometry, interior ports and filling. Colour components and weak partners account for all 24 weights. They provide no independent generation tag or named weak daughter of a weighed assembly. Extra material or family-sensitive interactions require their own records.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(audit(), indent=2) + "\n"
    if args.verify:
        assert result == OUTPUT.read_text()
    else:
        OUTPUT.write_text(result)
