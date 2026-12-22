"""Check which finite lepton premises the level-202 observer records establish."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path
import re

from ..lepton_search.four_collectors import measure as orbital
from ..lepton_search import shortlist_held_arrivals as charged


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
SCALE = 10**6


def detector(route, arms):
    """Both final signed reads for each unnormalized pointer branch."""
    for item in route[:-1]:
        a, b = (orbital.node(item[key]) for key in ("a", "b"))
        arms = [orbital.project(arm, a, b, 1) for arm in arms]
    a, b = (orbital.node(route[-1][key]) for key in ("a", "b"))
    return [
        [orbital.project(arm, a, b, sign)[b] ** 2 for sign in (1, -1)] for arm in arms
    ]


def pool(branches):
    return [sum(outcome) for outcome in zip(*branches, strict=True)]


def contrast(branch):
    return branch[0] - branch[1]


def circuit_annotation(route, stored):
    """Use the original booked route with either a passive copy or a path meter."""
    orbital.check_two_port_algebra(route)
    a, b = (orbital.node(route[0][key]) for key in ("a", "b"))
    first = orbital.project(orbital.prepare(route), a, b, 1)
    coherent = detector(route[1:], [first])[0]
    # The deposited appointment is fixed on both paths. A passive copy of the
    # appointment uses a single label and the two amplitudes are still summed.
    copied_appointment = {route[0]["sweep"]: detector(route[1:], [first])[0]}
    # The physical path meter entangles different orthogonal pointer states.
    resolved = detector(route[1:], [{a: first[a]}, {b: first[b]}])
    # A complementary read of the intact pointer sums and subtracts the two
    # alternatives. The factor 1/2 is the squared pointer overlap.
    complementary = [
        [p / 2 for p in branch]
        for branch in detector(
            route[1:], [{a: first[a], b: sign * first[b]} for sign in (1, -1)]
        )
    ]
    expected = {
        key: list(map(Fraction, value))
        for key, value in stored["arrival_probabilities"].items()
    }
    assert coherent == expected["coherent"]
    assert pool(list(copied_appointment.values())) == coherent
    assert pool(resolved) == pool(complementary) == expected["which_path"]
    assert all(contrast(outcome) == 0 for outcome in resolved)
    assert contrast(complementary[0]) == -contrast(complementary[1]) != 0
    assert contrast(expected["gateway_cut"]) == 0
    assert contrast(coherent) == Fraction(1, 2 ** len(route))
    for lab in stored["laboratories"]:
        assert all(sum(bank) == orbital.SHOTS for bank in lab.values())
    return {
        "leaves": len(route),
        "coherent_and_passively_copied_appointment_contrast": str(contrast(coherent)),
        "unread_orthogonal_pointer_contrast": str(contrast(pool(resolved))),
        "selective_path_joint_contrasts": [str(contrast(p)) for p in resolved],
        "complementary_pointer_joint_contrasts": [
            str(contrast(p)) for p in complementary
        ],
        "pooled_complementary_contrast": str(contrast(pool(complementary))),
        "cut_gateway_contrast": str(contrast(expected["gateway_cut"])),
    }


def phase_interval(bank):
    lo, hi = orbital.native.angle_read(bank["raw"], orbital.PHASE_COMPARISONS)
    reported = bank["phase_radians_99"]
    assert abs(reported[0] - max(0.0, lo)) < 1e-12 and abs(reported[1] - hi) < 1e-12
    return tuple(Fraction(str(endpoint)) for endpoint in reported)


def energy_witness(row, parent, first, second, registered):
    """Round the independently calibrated bounds outward to exact rationals."""
    parent_high = []
    clear_low = []
    for lab, (p, x, y) in enumerate(zip(parent, first, second, strict=True)):
        plo, phi = phase_interval(p)
        xlo, xhi = phase_interval(x)
        ylo, yhi = phase_interval(y)
        declared = registered[lab]
        assert abs(float(xlo + ylo - 2 * phi) - declared[0]) < 1e-12
        assert abs(float(xhi + yhi - 2 * plo) - declared[1]) < 1e-12
        parent_high.append(2 * phi)
        clear_low.append(xlo + ylo)
    limit = ceil(SCALE * max(parent_high))
    gap = floor(SCALE * min(clear_low))
    assert gap > limit
    return [row, limit, gap, gap - limit]


def shortlist_witness():
    data = charged.RECEIPT.read_bytes()
    result = json.loads(data)
    assert result["tested_candidates"] == 16 and len(result["registered_paths"]) == 32
    assert len(result["excluded_panels"]) == 0
    count = 0
    work_floors = []
    for path in result["registered_paths"]:
        for station in path["readouts"]:
            for line in station["arms"]["active"]:
                assert (
                    sum(map(sum, line["mark_location_counts_by_sign_word"]))
                    == charged.SHOTS
                )
                read = line["work_readouts"]["aligned_ground"]
                events = read["events_by_sign_word"]
                assert events["resolved_drop_two_collectors"] == events["positive_work"]
                assert sum(events["work_compatible_with_zero"]) == 0
                count += sum(events["positive_work"])
                work_bound = read[
                    "minimum_work_distance_from_zero_radians_for_resolved_drop"
                ]
                if work_bound is not None:
                    work_floors.append(Fraction(str(work_bound)))
    assert count == result["summary"]["active"]["aligned_ground_positive_work"]
    return {
        "receipt_sha256": sha256(data).hexdigest(),
        "resolved_events": count,
        "positive_additive_work_floor_in_microradians": floor(SCALE * min(work_floors)),
    }


def run():
    archived_data = orbital.RECEIPT.read_bytes()
    archived = json.loads(archived_data)
    result_data = orbital.RESULTS.read_bytes()
    result = json.loads(result_data)
    assert result["archive_receipt_sha256"] == sha256(archived_data).hexdigest()
    assert (
        archived["archive_uri"]
        == json.loads(charged.ENROLLMENT.read_bytes())["archive"]
    )
    circuits, energy_bounds = [], []
    apertures, terminal_arrivals = 0, 0
    for source, readers in zip(archived["cases"], result["cases"], strict=True):
        assert source["donor"] == readers["donor"]
        row = source["donor"]["core_row"]
        parent = readers["parent_clock"]["laboratories"]
        for item in readers["energy_budgets"]:
            i, j = item["arm_indices"]
            left, right = [
                readers["receiver_clocks"][k]["laboratories"] for k in (i, j)
            ]
            energy_bounds.append(
                energy_witness(
                    row,
                    parent,
                    left,
                    right,
                    item["two_positive_receiver_quanta_minus_maximum_parent_drop_99"],
                )
            )
        for path, read in zip(source["arms"], readers["arms"], strict=True):
            assert path["receiver"] == read["receiver"]
            orbital.check_two_port_algebra(path["outward"])
            outgoing = read["outward"]
            apertures += 1
            for lab, tags in zip(
                outgoing["laboratories"],
                outgoing["joint_retained_orbital_arrivals_by_terminal_tagword"],
                strict=True,
            ):
                assert sum(lab["retained"]) == orbital.SHOTS
                assert tags == [sum(lab["retained"][:2]), 0, 0, 0]
                terminal_arrivals += tags[0]
            if path["cycle"]:
                circuits.append(
                    {
                        "core_row": row,
                        **circuit_annotation(path["cycle"], read["cycle"]),
                    }
                )
    assert len(circuits) == 4 and apertures == 9 and len(energy_bounds) == 6
    theorem = HERE.joinpath("ObservedPremises.lean").read_text()
    for name, column in (("parentUpper", 1), ("clearLower", 2)):
        definition = re.search(
            rf"def {name} \(i : Fin 6\) : ℝ :=\s*!\[(.*?)\] i / {SCALE}", theorem
        )
        assert definition is not None
        assert list(map(int, definition[1].split(","))) == [
            bound[column] for bound in energy_bounds
        ]
    return {
        "collector_receipt_sha256": sha256(result_data).hexdigest(),
        "microradians": SCALE,
        "bounds_columns": [
            "core_row",
            "parent_drop_upper",
            "two_clear_quanta_lower",
            "work_floor",
        ],
        "collector_bounds": energy_bounds,
        "checked_apertures": apertures,
        "terminal_clear_tag_arrivals": terminal_arrivals,
        "other_terminal_tagword_arrivals": 0,
        "annotation_circuits": circuits,
        "charged_shortlist": shortlist_witness(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Lepton premise checks differ from the deposited receipt")
    print(payload, end="")


if __name__ == "__main__":
    main()
