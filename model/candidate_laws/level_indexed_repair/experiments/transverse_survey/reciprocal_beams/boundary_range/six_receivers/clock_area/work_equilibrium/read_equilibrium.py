"""Test which entropy maximum follows from observer 26's recorded early work."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from math import lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_joint import check  # noqa: E402


CELLS = tuple(product(range(3), repeat=2))
MARGINAL = (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4))


def log_certificate(terms):
    """For a rational linear form B in logs, report N and exp(N B) exactly."""
    weights = Counter()
    for weight, value in terms:
        if weight:
            assert value > 0
            weights[value] += weight
    power = lcm(*(v.denominator for v in weights.values()))
    exp_value = Fraction(1)
    for value, weight in weights.items():
        exp_value *= value ** int(power * weight)
    return power, exp_value


def divergence(data, reference):
    return [(mass, mass / reference[k]) for k, mass in data.items() if mass]


def entropy(table):
    return [(-weight, weight) for weight in table.values() if weight]


def check_gap(table, reference):
    assert sum(table.values()) == sum(reference.values()) == 1
    relative = divergence(table, reference)
    difference = entropy(reference) + [(-w, v) for w, v in entropy(table)]
    assert log_certificate(difference + [(-w, v) for w, v in relative])[1] == 1
    n, ratio = log_certificate(relative)
    assert (ratio == 1) == (table == reference)
    assert ratio >= 1
    return {"denominator": n, "exponential": str(ratio)}


def fractions(table):
    return [[str(table[x, y]) for y in range(3)] for x in range(3)]


def check_menu(measurements, q):
    groups = defaultdict(list)
    for mask, entry in measurements.items():
        groups[tuple(entry["sourceCounts"])].append(mask)
    classes = sorted(groups)
    assert classes == list(CELLS)
    assert [[len(groups[x, y]) for y in range(3)] for x in range(3)] == [
        [1, 2, 1],
        [2, 4, 2],
        [1, 2, 1],
    ]
    micro = {m: (q if row["early"] else 1 - q) / 8 for m, row in measurements.items()}

    def counts(weights):
        return {cell: sum(weights[m] for m in group) for cell, group in groups.items()}

    reference = counts(micro)
    for x, y in CELLS:
        parity_weight = 2 * (q if (x + y) % 2 == 0 else 1 - q)
        assert reference[x, y] == MARGINAL[x] * MARGINAL[y] * parity_weight

    def observations(weights):
        data = counts(weights)
        deadlines = Counter()
        for m, mass in weights.items():
            early = measurements[m]["early"]
            deadlines["true"] += mass * early
            deadlines["reverse"] += mass * (not early)
            deadlines["blind"] += mass
        marginal_x = tuple(sum(data[x, y] for y in range(3)) for x in range(3))
        marginal_y = tuple(sum(data[x, y] for x in range(3)) for y in range(3))
        return marginal_x, marginal_y, deadlines

    observed = observations(micro)
    assert observed == (MARGINAL, MARGINAL, {"true": q, "reverse": 1 - q, "blind": 1})

    # Per unit of the truthful early-work fraction, each early placement
    # gains one eighth and each late placement loses one eighth. The actual
    # local counts tell which of the nine cells receives that differential.
    tangent = counts(
        {m: Fraction(1 if row["early"] else -1, 8) for m, row in measurements.items()}
    )
    assert sum(tangent.values()) == 0
    assert all(sum(tangent[x, y] for y in range(3)) == 0 for x in range(3))
    assert all(sum(tangent[x, y] for x in range(3)) == 0 for y in range(3))
    price = [(-tangent[cell], reference[cell]) for cell in CELLS]
    odds = (1 - q) / q
    assert log_certificate(price + [(-1, odds)])[1] == 1

    # Four even corners give a switch with no effect on the three deadlines
    # or either regional count marginal. Zero-weight cells are intentional.
    corner = micro.copy()
    for (x, y), group in groups.items():
        if x != 1 and y != 1:
            for m in group:
                corner[m] *= 2 if x == y else 0
    corner_counts = counts(corner)
    assert observations(corner) == observed
    assert corner_counts[0, 0] == 2 * reference[0, 0] == q / 4
    corner_gap = check_gap(corner_counts, reference)
    gap = divergence(corner_counts, reference)
    assert log_certificate(gap + [(-q / 2, Fraction(2))])[1] == 1

    # Distinct clock books inside (1,1) also distinguish preparations which
    # agree on the complete count table. The finer funded histories matter.
    central = groups[1, 1]
    clock_classes = sorted({tuple(measurements[m]["local47"]) for m in central})
    assert clock_classes == [(3, 0, 1), (3, 3, 4)]
    hidden = micro.copy()
    for m in central:
        hidden[m] *= 2 if tuple(measurements[m]["local47"]) == clock_classes[0] else 0
    assert counts(hidden) == reference and observations(hidden) == observed
    hidden_gap = check_gap(hidden, micro)
    assert log_certificate(divergence(hidden, micro) + [(-q / 2, Fraction(2))])[1] == 1

    # The twelve distinguishable local clock words are another legitimate
    # record alphabet. On it, fixing work alone makes all six words within
    # a class equiprobable. The actual placement menu has two multiplicities.
    clock_mass = Counter()
    for m, row in measurements.items():
        clock_mass[row["early"], tuple(row["local47"])] += micro[m]
    clock_max = {key: (q if key[0] else 1 - q) / 6 for key in clock_mass}
    for early in (True, False):
        total = q if early else 1 - q
        conditional = sorted(
            v / total for (key, _), v in clock_mass.items() if key == early
        )
        assert conditional == [Fraction(1, 8)] * 4 + [Fraction(1, 4)] * 2
    clock_gap = check_gap(clock_mass, clock_max)
    assert (
        log_certificate(
            divergence(clock_mass, clock_max) + [(Fraction(-1, 2), Fraction(9, 8))]
        )[1]
        == 1
    )

    # Equal prior weights on the nine cells would be a different catalogue.
    equal_cells = {c: (q / 5 if sum(c) % 2 == 0 else (1 - q) / 4) for c in CELLS}
    assert sum(equal_cells.values()) == 1 and equal_cells != reference

    return {
        "qualifiedFrequency": str(q),
        "exponentialEntropySlopePerEarlyFraction": str(odds),
        "exponentialEntropySlopePerReversedFraction": str(1 / odds),
        "trueReversedBlind": [str(q), str(1 - q), "1"],
        "maximumCountTable": fractions(reference),
        "sameMargsAndWorkAlternative": fractions(corner_counts),
        "eventX0Y0": [str(reference[0, 0]), str(corner_counts[0, 0])],
        "jointEntropyDeficit": corner_gap,
        "withinCellClockPatterns": [list(x) for x in clock_classes],
        "completePlacementEntropyDeficitWithSameJoint": hidden_gap,
        "differentBlindNineCellMaximum": fractions(equal_cells),
        "twelveClockWordsEntropyDeficitAtFixedWork": clock_gap,
    }


def run():
    original = check()
    rows = original["sourceAndDeadline"]
    assert (
        len(rows) == 16
        and original["surveyWindows"] == 144
        and original["paidTrials"] == 54
    )
    canonical = json.loads((HERE.parent / "readings.json").read_text())
    assert json.loads(json.dumps(original)) == canonical
    assert original["slowTriangle"]["sidesSquared"] == ["1/4", "1/4", "3/4"]
    # The existing receipt reader checks the actual task, its marker, its
    # bilateral identity and both controls on every branch and survey order.
    menus = [check_menu(rows, q) for q in map(Fraction, ("1/4", "1/2", "3/4", "5/8"))]
    return {
        "opening": original["opening"],
        "paidControlsAndTrials": original["paidTrials"],
        "receivingSurveyWindows": original["surveyWindows"],
        "menus": menus,
        "areaInFixedDetectorCoordinates": original["slowTriangle"],
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "Nine count cells, both deadline controls and the two entropy deficits verified."
    )
