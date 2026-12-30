"""Compare the five-level charge code to the nine readings and a control chamber."""

from itertools import product
import json
from math import cos, pi
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OCCUPANCIES = list(product((0, 1), repeat=5))


def phases(weights, odd=False):
    return {
        sum(n * x for n, x in zip(pattern, weights, strict=True)) % 9
        for pattern in OCCUPANCIES
        if not odd or sum(pattern) % 2
    }


def compare():
    thirds = {sum(w[:3]) - 3 * w[4] for w in OCCUPANCIES}
    assert thirds == set(range(-3, 4))
    assert {k % 9 for k in thirds} == set(range(9)) - {4, 5}
    # Diagonalize the two-dimensional weak block. The cube and determinant
    # restrict the exponents under the independently specified coarse turn.
    valid = {}
    for c, u, d in product(range(9), repeat=3):
        if (3 * c % 9, 3 * u % 9, 3 * d % 9, (3 * c + u + d) % 9) != (3, 0, 0, 0):
            continue
        weights = (c, c, c, u, d)
        seen = phases(weights)
        assert (len(seen) == 9) == ({1, 4, 7} <= seen) == (u == d == 3)
        assert len(phases(weights, odd=True)) < 9
        if u == d == 3:
            assert (c - (-2)) % 9 in (0, 3, 6)
            assert (d - (u + d)) % 9 == 6
        else:
            assert {u, d} == {0, 6}
            assert set(range(9)) - seen == {1: {4, 5}, 4: {2, 7}, 7: {1, 8}}[c]
        valid[c, u, d] = len(seen)
    assert len(valid) == 9 and sum(k == 9 for k in valid.values()) == 3
    assert phases((-2, -2, -2, 3, 3)) == set(range(9))
    # A split colour block can realize all residues without equal weak phases.
    assert phases((1, 4, 7, 0, 6), odd=True) == set(range(9))
    # Sharpness of the one-eighteenth bound. Free exposure, common zero.
    errors = [min(abs((2 * j - 3 * k + 9) % 18 - 9) for k in thirds) for j in range(9)]
    assert max(errors) == 1
    print("Admissible roots and number of distinct phases", valid)
    print(
        "Maximum forced projection for a unit-normalized seven-phase fit", cos(pi / 9)
    )


def instrument():
    # This verifies the display response to supplied loads only.
    chamber = run_path(str(HERE.parent / "chamber/read.py"))
    chamber["reference"]()
    old = chamber["METER"]["read_archive"](HERE.parent / "chamber/books.json.gz")
    labels, readings = chamber["classify"](old)
    chamber["compare"](
        json.loads((HERE.parent / "chamber/preparations.json").read_text()),
        labels,
        readings,
    )
    # For the lower component relative to the determinant the two predicted
    # phase differences are zero and -1/3 turn, respectively.
    assert labels["1"] == 0 and labels["3"] == -1
    assert readings["3"][0] - readings["1"][0] > 383
    assert readings["3"][1] - readings["1"][1] < -221


if __name__ == "__main__":
    assert __debug__
    compare()
    instrument()
