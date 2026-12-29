"""Match the two enrolled readers and check the controls for the mean volume test."""

from fractions import Fraction
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CALLS = HERE.parent
TRIANGLE = CALLS.parents[1]


def mean_volume_difference(pairs, areas, heights):
    def volume(mask):
        return areas[mask] * heights[mask] / 3

    return sum(volume(o) - volume(e) for e, o in pairs) / len(pairs)


def main():
    optical = json.loads((TRIANGLE / "ranging/source_pair/pairs.json").read_text())
    endpoints = json.loads((CALLS / "local-comparisons.json").read_text())
    panel = optical["pairs"]["1503"]
    pairs = [(row["even"], row["odd"]) for row in panel]
    assert all(e.bit_count() % 2 == 0 and o.bit_count() % 2 == 1 for e, o in pairs)
    assert sorted(e for pair in pairs for e in pair) == list(range(16))
    assert [(r["even"], r["odd"]) for r in panel if r["oddWord"] != r["evenWord"]] == [
        (10, 11)
    ]
    classes = endpoints["1503"]["calls"]["9+11"]["equalRecordClasses"]
    assert {frozenset(group) for group in classes} == {
        frozenset(pair) for pair in pairs
    }
    remembered = endpoints["1503"]["withPreparation"]["9+11"]
    assert remembered["maximumCorrectOf16"] == 16

    # Effective area is in units of b = 4 ln(3)/eta, so the sum of
    # odd-minus-even areas must be one. Only the observed timing words enter.
    words = {r[k]: tuple(r[k + "Word"]) for r in panel for k in ("odd", "even")}
    areas = {m: Fraction(1 + (word == words[11])) for m, word in words.items()}
    assert areas[11] - areas[10] == sum(areas[o] - areas[e] for e, o in pairs) == 1
    heights = {m: Fraction(1) for m in words}
    assert mean_volume_difference(pairs, areas, heights) == Fraction(1, 24)

    # Allow a richer independent height reading. Only two other odd-source
    # heights shorten while 11/10 keep equal height. Mean volume now agrees.
    shorter = heights | {1: Fraction(1, 2), 2: Fraction(1, 2)}
    assert mean_volume_difference(pairs, areas, shorter) == 0
    assert shorter[10] == shorter[11]

    # Allow a richer area reading instead. The extra negative area difference
    # compensates at twice the height, with unchanged heights in every pair.
    other_areas = {m: Fraction(2) for m in words} | {11: Fraction(4), 1: Fraction(1)}
    other_heights = heights | {0: Fraction(2), 1: Fraction(2)}
    assert sum(other_areas[o] - other_areas[e] for e, o in pairs) == 1
    assert all(other_heights[e] == other_heights[o] for e, o in pairs)
    assert mean_volume_difference(pairs, other_areas, other_heights) == 0
    print(
        "Checked seven area ties, eight endpoint ties, and both equal-mean-volume controls."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
