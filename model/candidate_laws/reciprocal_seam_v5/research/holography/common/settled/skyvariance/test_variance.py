import json
from fractions import Fraction as F
from itertools import product

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyvariance import (
    variance as v,
)


def test_receipt():
    got = v.run()
    assert got == json.loads((v.HERE / "result.json").read_text())
    assert abs(got["clock_echo_q"] - got["held_q"]) < 0.001
    assert got["cap"] < 0.5
    assert got["nineteen"]["means"] == ["63/16", "3", "6"]
    assert all(row["variance_lower"] > 0.99 for row in got["readers"])


def test_pairs():
    # Two independent draws give twice the variance by differencing.
    for heights, expected in (
        ([1, 1, 2, 2], F(1, 4)),
        ([1] * 4 + [3] * 4, F(1)),
        ([3] * 48 + [5] * 6 + [6] * 10, F(1383, 1024)),
        ([3] * 40 + [4] * 12 + [5] * 6 + [6] * 6, F(999, 1024)),
        ([F(63, 16)] * 8 + [3] * 7 + [6], F(585, 1024)),
    ):
        assert (
            sum((x - y) ** 2 for x, y in product(heights, repeat=2))
            == 2 * len(heights) ** 2 * expected
        )


def test_bins():
    # Independent enumeration by numbers of public answers, without solving
    # the moment constraint or assuming the first level equals three.
    rows = []
    for h in range(4):
        unit = 64 >> h
        for i, j, k in product(range(1, 9), range(17), range(33)):
            masses = [unit * i, (unit // 2) * j, (unit // 4) * k]
            tail = 64 - sum(masses)
            if tail < 4 or masses[0] < 28 or tail % (unit // 8):
                continue
            if masses[1] + 2 * masses[2] + 3 * tail == 42:
                rows.append((h, [*masses, tail]))
    assert rows == [(d["low"], d["mass"]) for d in v.narrow()]


def test_single_echo():
    # Sharp letters before averaging. BD always misses, AC hits in 9/16.
    miss, hit = F(23, 64), F(55, 64)
    vacant = [miss, miss + (hit - miss) * F(9, 16)]
    assert vacant == [F(23, 64), F(41, 64)]
    actual, marked = v.echo()
    assert abs(actual["contrast"] - 2 * (vacant[1] - vacant[0])) < 1e-13
    assert abs(marked["contrast"]) < 1e-13
