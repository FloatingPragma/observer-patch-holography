"""Fit two work-meter coefficients on Level 13 and test them on Level 202."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from math import gcd
from pathlib import Path

from ...receipts import matches
from .source import BOARDS, CLASSES, RELATIONS, gather, pinned, require


HERE = Path(__file__).resolve().parent
OBSERVATIONS = "17b1781cfe0069ca311eb754c0488b8be5788e42c88c4d127fc3faf89360329d"


def normal(x, y):
    """Canonical integer meter direction perpendicular to a nonzero difference."""
    divisor = gcd(x, y)
    a, b = y // divisor, -x // divisor
    return (-a, -b) if a < 0 or a == 0 and b < 0 else (a, b)


def scalar(direction, site, bond):
    return direction[0] * site + direction[1] * bond


def projections(cells, direction):
    strata = defaultdict(Counter)
    for shape, sign, price, site, bond, count, *_ in cells:
        strata[shape, sign, price][scalar(direction, site, bond)] += count
    return strata


def fit(cells, direction):
    predictions = {}
    for signature, values in projections(cells, direction).items():
        predictions[signature] = min(values, key=lambda score: (-values[score], score))
    return predictions


def birth_score(cells, direction, predictions):
    correct = unknown = total = 0
    for signature, values in projections(cells, direction).items():
        n = sum(values.values())
        total += n
        if signature in predictions:
            correct += values[predictions[signature]]
        else:
            unknown += n
    return {"correct": correct, "incorrect": total - correct - unknown, "unseen": unknown, "total": total}


def birth_directions(cells):
    groups = defaultdict(set)
    for shape, sign, price, site, bond, *_ in cells:
        groups[shape, sign, price].add((site, bond))
    directions = {(1, 0), (0, 1)}
    for values in groups.values():
        for (x, y), (u, v) in combinations(values, 2):
            directions.add(normal(x - u, y - v))
    return directions


def meeting_score(cells, direction):
    total = sum(row[4] for row in cells)
    nonzero = sum(n for _, _, site, bond, n in cells if scalar(direction, site, bond) != 0)
    return {"additive": total - nonzero, "nonadditive": nonzero, "total": total}


def best(options, objective):
    return min(options, key=lambda d: (-objective(d), abs(d[0]) + abs(d[1]), d))


def one_birth(train, held):
    d0 = best(birth_directions(train), lambda d: birth_score(train, d, fit(train, d))["correct"])
    optimum = best(birth_directions(held), lambda d: birth_score(held, d, fit(held, d))["correct"])
    rows = []
    for d in dict.fromkeys((d0, (1, 0), (1, -1), (2, 1))):
        prediction = fit(train, d)
        rows.append({"coefficients": list(d), "calibration": birth_score(train, d, prediction),
                     "transfer": birth_score(held, d, prediction)})
    pred = fit(train, d0)
    def by_shape(rows):
        return {key: birth_score([r for r in rows if (r[0] == 0) == extra], d0, pred)
                for key, extra in (("complete", False), ("supplemental", True))}
    return {"calibration_winner": list(d0), "controls_and_transfer": rows,
            "winning_score_by_coverage": [by_shape(cells) for cells in (train, held)],
            "held_board_optimal_coefficients": list(optimum),
            "held_board_maximum_correct_after_refitting": birth_score(held, optimum, fit(held, optimum))["correct"],
            "unseen_held_signatures": sorted([list(k) for k in fit(held, d0).keys() - pred.keys()])}


def four_arm(train, held):
    def directions(rows):
        return {(1, 0), (0, 1)} | {normal(s, b) for _, _, s, b, _ in rows if s or b}
    d0 = best(directions(train), lambda d: meeting_score(train, d)["additive"])
    d1 = best(directions(held), lambda d: meeting_score(held, d)["additive"])
    quiet = []
    for rows in (train, held):
        readings = [(s, b, n) for _, contact, s, b, n in rows if contact == "quiet"]
        total = sum(n for _, _, n in readings)
        fails = sum(n for s, b, n in readings if s or b)
        quiet.append({"additive": total - fails, "nonadditive": fails, "total": total})
    return {"calibration_winner": list(d0), "held_board_optimal_coefficients": list(d1),
            "controls_and_transfer": [{"coefficients": list(d), "calibration": meeting_score(train, d),
                                       "transfer": meeting_score(held, d)}
                                      for d in dict.fromkeys((d0, (1, 0), (0, 1), (2, 1)))],
            "held_out_by_relation": {kind: meeting_score([r for r in held if r[0] == kind], d0)
                                     for kind in RELATIONS},
            "quiet_joint_service": quiet}


def protected(cells):
    observations = cells["births"]
    one = [r for r in observations if r[2] == 1]
    exact = sum(r[5] for r in one if r[3:5] == [-1, -1])
    n = sum(r[5] for r in one)
    require(exact == n and cells["one_half_gap_added_removed_changed_homes"] == [[0, 1, 2, n]],
            "One-half-gap hold has an extra change")
    matches_rule = Counter()
    for relation, left, right, count in cells["two_one_half_gap_meetings_relation_restored_loads"]:
        require(left == right, "Holding both single-half-gap births exposes an opposite pair")
        matches_rule[relation] += count
    other_measured = [r for r in observations if r[2] > 1]
    return {"one_half_gap_births": n, "both_work_readings_predicted": exact,
            "both_prices_one_encounters_by_footprint": dict(matches_rule),
            "larger_price_births": sum(r[5] for r in other_measured),
            "larger_price_failures_of_same_prediction": sum(r[5] for r in other_measured if r[3:5] != [-1, -1])}


def run(data):
    require(data["shape_codes"] == list(CLASSES), "Unknown source classes")
    return {"calibration_board": "l13", "transfer_board": "l202",
            "one_birth": one_birth(*(data[b]["births"] for b in BOARDS)),
            "four_arm": four_arm(*(data[b]["meetings"] for b in BOARDS)),
            "one_half_gap_rule": {b: protected(data[b]) for b in BOARDS}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, help="Rebuild the sufficient statistics from this collider checkout.")
    parser.add_argument("--verify", action="store_true", help="Compare the calculated result with the typed receipt.")
    args = parser.parse_args()
    data = json.loads(pinned(HERE / "observations.json", OBSERVATIONS))
    if args.collider is not None:
        require(matches(HERE / "observations.json", gather(args.collider)), "Collider observations differ")
    result = run(data)
    if args.verify:
        require(matches(HERE / "result.json", result), "Work inference receipt differs")
        print("Verified both collider work surveys and their held-board transfer")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
