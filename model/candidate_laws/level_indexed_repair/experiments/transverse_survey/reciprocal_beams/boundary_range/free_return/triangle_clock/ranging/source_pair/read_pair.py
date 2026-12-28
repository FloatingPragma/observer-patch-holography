"""Find the part of the required area change invisible to all six return times."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RANGING = HERE.parent
TRIANGLE = RANGING.parent


def clock_word(rows, seed, placement):
    clocks = []
    for target in (13, 51, 1):
        reading = rows[f"{seed}/{placement}/{target}"]
        assert reading["sourceParity"] == placement.bit_count() % 2
        for mode in ("reply", "wait"):
            pulse = reading[mode]
            clocks.append(None if pulse is None else pulse["localReferenceIntervals"])
    return clocks


def run():
    results = {}
    for file in ("readings.json", "held-readings.json"):
        results.update(json.loads((RANGING / file).read_text())["results"])

    comparisons = {}
    for seed in (1501, 1502, 1503):
        pairs = []
        for low in range(0, 16, 2):
            # The only changed initial grant is at home 0 or 3. Orient each
            # difference by the measured source group regardless of the payer.
            even, odd = sorted((low, low + 1), key=lambda m: m.bit_count() % 2)
            left = clock_word(results, seed, even)
            right = clock_word(results, seed, odd)
            pairs.append(dict(even=even, odd=odd, evenWord=left, oddWord=right))
        comparisons[str(seed)] = pairs

    changes = {
        seed: [
            (case["even"], case["odd"])
            for case in pairs
            if case["evenWord"] != case["oddWord"]
        ]
        for seed, pairs in comparisons.items()
    }
    assert changes == {"1501": [], "1502": [], "1503": [(10, 11)]}

    # These within-flight inequalities are reconstructed by ../../read_triangle.py
    # from observer 47's matched, ordinary, unsteered transfers.
    flights = run_path(str(TRIANGLE / "read_triangle.py"))
    raw = flights["load"](TRIANGLE.parent / "held-books.json.gz")["1503/11"]
    record = flights["measure"](1503, 11, raw)
    witness = record["bestPerimeter"]
    assert witness["grant"] == 43 and witness["edgeCounts"] == [2, 2, 2]
    assert witness["issued"][1][::2] == [47, 1921]
    assert witness["received"][2][::2] == [47, 1923]
    rows = record["jointPerimeter"]["inequalities"]
    assert [[2, 2, 2], 3] in rows
    equal_side = Fraction(1, 2)
    assert all(sum(counts) * equal_side <= span for counts, span in rows)
    # The measured perimeter cap is 3/2. A triangle of that perimeter has
    # area <= P²/(12 sqrt(3)), attained by the feasible equilateral triple.
    # Store the exact coefficient of sqrt(3), in units of (cT)².
    cap = (3 * equal_side) ** 2 / 36
    required = Fraction(8, 2)  # signed sum of eight normalized gaps, in ln(3)
    # For the earlier illustrative calibration K = 8 sqrt(3) ln(3),
    # K times the cap is 8*3*cap ln(3).
    least_other_gap = (required - 8 * 3 * cap) / 7
    return dict(
        pairs=comparisons,
        exceptionalPair=dict(opening=1503, even=10, odd=11),
        freeFlightWitness=witness,
        withinFlightCapInSqrtThree=str(cap),
        necessaryCalibrationInLogThreeOverSqrtThree=str(required / cap),
        illustrativeMinimumUnseenGapInLogThree=str(least_other_gap),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    path = HERE / "pairs.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("All 24 matched switches and the sharp within-flight area cap verified.")
