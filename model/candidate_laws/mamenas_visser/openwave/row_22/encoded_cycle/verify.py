"""Reduce the receiving-start banks without the acquisition or instrument code."""

import gzip
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import file_digest
from itertools import combinations, product
from math import acos, cos, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAMILY = 65_536
LOG_BUDGET = log(2 * FAMILY / 0.01)
SIGNS = ("+", "-")
ARMS = ("split", "together", "undo")
PROBABILITY_PAD = 1e-12
ANGLE_PAD = 1e-12
CUBIC_PHASES = (-4 * pi / 3, -2 * pi / 3, 2 * pi / 3, 4 * pi / 3)


def digest(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def critical_angles():
    """Units of pi, with phase-gap multipliers up to four."""
    return sorted(
        {
            theta
            for multiplier in range(1, 5)
            for orientation in (1, -1)
            for winding in range(3)
            if 0
            < (theta := (Fraction(orientation * 2, 3) + 2 * winding) / multiplier)
            <= 1
        }
    )


def radius(n, rounding):
    assert n > 0
    return sqrt(LOG_BUDGET / (2 * n)) + rounding


def decode(bank, signs, budget):
    n = len(signs)
    starts = 2 ** (29 + 2 * n)
    rounding = 8e-14 * 4**n
    assert len(bank) == 8 * n + 2
    assert all(type(count) is int and count >= 0 for count in bank)
    assert sum(bank) == starts
    remaining = starts
    for step, sign in enumerate(signs):
        assert sign in (-1, 1)
        first_failure = bank[8 * step : 8 * (step + 1)]
        selected = 1 if sign == 1 else 5
        for i, count in enumerate(first_failure):
            if i == selected or i % 4 in (0, 3):
                assert count == 0
            else:
                assert abs(count / remaining - 0.25) <= radius(remaining, rounding)
        remaining -= sum(first_failure)
    assert remaining == sum(bank[-2:])
    budget.append(1 + 3 * n)
    return bank[-2] / remaining, radius(remaining, rounding), remaining


def known(reading, probability):
    value, allowance, _ = reading
    assert abs(value - probability) <= allowance
    return abs(value - probability) + allowance


def pair_difference(first, second):
    return first[0] - second[0], first[1] + second[1]


def equal(first, second):
    delta, error = pair_difference(first, second)
    assert abs(delta) <= error
    return abs(delta) + error


def decode_arms(raw, signs, budget):
    assert set(raw) == set(ARMS)
    sequence = {"split": signs, "together": signs * 2, "undo": signs + signs[::-1]}
    return {name: decode(raw[name], sequence[name], budget) for name in ARMS}


def route_words(case):
    root = case["root"]
    face = case["face"]
    assert len(face) == len(set(face)) == 3 and root in face
    a, b = sorted(set(face) - {root})
    forward = (root, a, b, root)
    return set(product((forward, forward[::-1]), product((1, -1), repeat=3)))


def controls(raw, angles, budget):
    assert set(raw) == {"parked", *map(str, angles)}
    readings = {name: decode(bank, (), budget) for name, bank in raw.items()}
    deviations = [known(readings["parked"], 1)]
    for angle in angles:
        probability = ((1 + 2 * cos(pi * angle)) / 3) ** 2
        deviations.append(known(readings[str(angle)], probability))
    return readings, max(deviations)


def angle_interval(reading):
    probability, error, _ = reading
    lower = probability - error - PROBABILITY_PAD
    upper = min(1.0, probability + error + PROBABILITY_PAD)
    # A proper rotation has trace at least -1, so p > 1/9 selects the
    # positive square root of its trace-pair return.
    assert 1 / 9 < lower <= upper <= 1
    return (
        max(0.0, acos((3 * sqrt(upper) - 1) / 2) - ANGLE_PAD),
        acos((3 * sqrt(lower) - 1) / 2) + ANGLE_PAD,
    )


def unequal_word_pairs(words):
    """Bound relative phases of the two independent, different rotation words."""
    closest = None
    pairs = 0
    for (word_a, angle_a), (word_b, angle_b) in combinations(words, 2):
        pairs += 1
        # Each copy contributes a coefficient in {-2,-1,0,1,2}.
        # On the positive-trace branch each angle is less than pi/2,
        # so no other nontrivial cubic lift can occur in this range.
        assert 2 * (angle_a[1] + angle_b[1]) < 2 * pi
        for coeff_a, coeff_b in product(range(-2, 3), repeat=2):
            a0, a1 = sorted(coeff_a * angle for angle in angle_a)
            b0, b1 = sorted(coeff_b * angle for angle in angle_b)
            low, high = a0 + b0 - ANGLE_PAD, a1 + b1 + ANGLE_PAD
            for phase in CUBIC_PHASES:
                gap = max(low - phase, phase - high) - ANGLE_PAD
                assert gap > 0
                if closest is None or gap < closest["gap_lower_radians"]:
                    closest = {
                        "gap_lower_radians": gap,
                        "word_a": {
                            "route": word_a[0],
                            "signs": word_a[1],
                            "angle": angle_a,
                        },
                        "word_b": {
                            "route": word_b[0],
                            "signs": word_b[1],
                            "angle": angle_b,
                        },
                        "coefficients": [coeff_a, coeff_b],
                        "relative_phase_interval": [low, high],
                        "cubic_phase_radians": phase,
                    }
    assert pairs == 120
    return {"pairs": pairs, "closest": closest}


def verify_case(case, reference, angles, budget):
    if case["face"] is None:
        assert set(case) == {"kind", "root", "face"}
        return None
    assert set(case["parked"]) == set(SIGNS)
    parked = {s: decode(case["parked"][s], (), budget) for s in SIGNS}
    expected = route_words(case)
    closest = None
    control_differences = []
    loss_bounds = []
    split_admissions = []
    split_values = []
    word_angles = []
    for word in case["words"]:
        key = tuple(word["route"]), tuple(word["signs"])
        expected.remove(key)
        signs = key[1]
        trace = decode_arms(word["trace"], signs, budget)
        split_admissions.append(trace["split"][2])
        split_values.append(trace["split"][0])
        word_angles.append((key, angle_interval(trace["split"])))
        for cname in ("together", "undo"):
            control_differences.append(equal(trace[cname], reference["parked"]))
        for angle in angles:
            delta, error = pair_difference(trace["split"], reference[str(angle)])
            gap = abs(delta) - error
            assert gap > 0
            if closest is None or gap < closest["gap_lower"]:
                closest = {
                    "route": list(key[0]),
                    "signs": list(signs),
                    "angle_in_pi": str(angle),
                    "gap_lower": gap,
                    "observed_difference": delta,
                    "combined_radius": error,
                }
        assert set(word["same_source"]) == set(SIGNS)
        for s in SIGNS:
            comparison = decode_arms(word["same_source"][s], signs, budget)
            change, error = pair_difference(parked[s], comparison["split"])
            loss_bounds.append(change - error)
            if change < 0:
                assert -change <= error
            for cname in ("together", "undo"):
                control_differences.append(equal(comparison[cname], parked[s]))
    assert not expected
    return {
        "words": len(case["words"]),
        "closest": closest,
        "unequal_words": unequal_word_pairs(word_angles),
        "max_joint_control_difference_upper": max(control_differences),
        "min_trace_split_admissions": min(split_admissions),
        "trace_split_estimate_range": [min(split_values), max(split_values)],
        "same_source_split_losses_resolved": sum(bound > 0 for bound in loss_bounds),
        "max_same_source_split_loss_lower": max(0.0, *loss_bounds),
    }


def summarize(cases):
    measured = {label: case for label, case in cases.items() if case is not None}
    label, closest = min(
        measured.items(), key=lambda entry: entry[1]["closest"]["gap_lower"]
    )
    return {
        "cases": len(cases),
        "eligible": len(measured),
        "excluded_words": sum(case["words"] for case in measured.values()),
        "closest": {"case": label, **closest["closest"]},
        "max_joint_control_difference_upper": max(
            case["max_joint_control_difference_upper"] for case in measured.values()
        ),
        "min_trace_split_admissions": min(
            case["min_trace_split_admissions"] for case in measured.values()
        ),
        "trace_split_estimate_range": [
            min(case["trace_split_estimate_range"][0] for case in measured.values()),
            max(case["trace_split_estimate_range"][1] for case in measured.values()),
        ],
        "same_source_split_losses_resolved": sum(
            case["same_source_split_losses_resolved"] for case in measured.values()
        ),
        "max_same_source_split_loss_lower": max(
            case["max_same_source_split_loss_lower"] for case in measured.values()
        ),
    }


def read():
    with gzip.open(HERE / "records.json.gz", "rt") as source:
        data = json.load(source)
    for key, path in {
        "design_sha256": HERE / "DESIGN.md",
        "acquisition_sha256": HERE / "measure.py",
        "formation_sha256": HERE.parent / "transported_phase/formation.json",
        "closed_route_code_sha256": HERE.parent / "closed_route/measure.py",
        "transport_code_sha256": HERE.parent / "transported_phase/measure.py",
        "writer_source_sha256": HERE.parent / "flux_work/RECORDS.json",
    }.items():
        assert data[key] == digest(path)
    angles = critical_angles()
    assert [Fraction(*pair) for pair in data["angles"]] == angles
    assert len(data["stations"]) == 2
    assert len({station["label"] for station in data["stations"]}) == 2
    assert len({station["seed"] for station in data["stations"]}) == 2
    with gzip.open(HERE.parent / "closed_route/records.json.gz", "rt") as source:
        prior = json.load(source)
    assert prior["formation_sha256"] == data["formation_sha256"]
    previous_cases = {
        station["label"]: station["cases"] for station in prior["stations"]
    }
    assert set(previous_cases) == {station["label"] for station in data["stations"]}
    budget = []
    groups = defaultdict(dict)
    largest_control_difference = 0.0
    unequal_by_station = {}
    for station in data["stations"]:
        reference, deviation = controls(station["controls"], angles, budget)
        largest_control_difference = max(largest_control_difference, deviation)
        old = previous_cases[station["label"]]
        unequal_pairs = {}
        assert len(station["cases"]) == 12 and set(station["cases"]) == set(old)
        for name, case in station["cases"].items():
            assert case["kind"] in {"writer", "L13"}
            assert all(case[key] == old[name][key] for key in ("kind", "root", "face"))
            assert name.startswith(case["kind"] + "/")
            reported = verify_case(case, reference, angles, budget)
            if reported is not None:
                unequal_pairs[name] = reported["unequal_words"]
            if name.endswith("/matched_vacancy"):
                group = "writer_vacancy"
                assert reported["same_source_split_losses_resolved"] == 0
            elif case["kind"] == "writer":
                group = "writer_pin"
            else:
                group = "L13"
            groups[group][f"{station['label']}/{name}"] = reported
        nearest_case, nearest = min(
            unequal_pairs.items(),
            key=lambda row: row[1]["closest"]["gap_lower_radians"],
        )
        pair_count = sum(case["pairs"] for case in unequal_pairs.values())
        assert pair_count == 1080
        unequal_by_station[str(station["label"])] = {
            "pairs": pair_count,
            "closest": {"case": nearest_case, **nearest["closest"]},
        }
    assert sum(budget) <= FAMILY
    summaries = {name: summarize(cases) for name, cases in groups.items()}
    for name, expected in {
        "writer_pin": (4, 4, 64),
        "writer_vacancy": (4, 4, 64),
        "L13": (16, 10, 160),
    }.items():
        summary = summaries[name]
        assert (
            summary["cases"],
            summary["eligible"],
            summary["excluded_words"],
        ) == expected
    gap = min(summary["closest"]["gap_lower"] for summary in summaries.values())
    return {
        "primitive_count_budget": sum(budget),
        "required_angles_in_pi": [str(angle) for angle in angles],
        "minimum_separation_lower": gap,
        "largest_angular_calibration_difference_upper": largest_control_difference,
        "cohorts": summaries,
        "unequal_words_within_face": {
            "probability_padding": PROBABILITY_PAD,
            "angle_padding_radians": ANGLE_PAD,
            "pairs": sum(row["pairs"] for row in unequal_by_station.values()),
            "minimum_separation_lower_radians": min(
                row["closest"]["gap_lower_radians"]
                for row in unequal_by_station.values()
            ),
            "by_station": unequal_by_station,
        },
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
