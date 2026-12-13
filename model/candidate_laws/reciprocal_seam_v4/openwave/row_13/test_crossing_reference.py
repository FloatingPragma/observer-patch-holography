"""Test rank incidence, signs, port identity and all six-column certificates."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import crossing_reference as c

DATA = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(c.read(), DATA)
    for key in ("meeting", "odd"):
        assert DATA["start"][key] == DATA["uninterrupted"]["0"][key]
    for series in ("start", "flagged"):
        a = DATA[series]
        assert max(abs(2 * np.array(a["minus"]) - a["odd"])) <= 1
        assert a["octet_before"] == a["no_cross_octet"]
    b = DATA["flagged"]
    assert max(b["octet_before"]) == 0
    for x, y, z in zip(b["meeting"], b["odd"], b["octet_after"], strict=True):
        assert abs(x - 3 * y) <= 2
        assert abs(4 * x - 9 * z) <= 6


def above(values, bound):
    c.e.certify(list(map(int, values)), bound)


def test_integer_means():
    for t, row in DATA["uninterrupted"].items():
        a, b = (np.array(row[k]) for k in ("meeting", "odd"))
        above(a, 358000000)
        above(2 * b - a, 103000000)
        above(1000 * b - 583 * a, 100000000)
        if int(t) >= 48:
            above(2 * b - a, 178000000)
        if t == "0":
            above(a, 599900000)
            above(b, 546000000)
            above(1000 * b - 894 * a, 150000000)
    a = DATA["flagged"]
    above(a["meeting"], 1980000)
    above(a["octet_after"], 880000)
    above(10 * np.array(a["meeting"]) - a["flag"], 100000)


def test_counting_and_angles():
    b = DATA["limits"]
    assert b["weights"] == [27994, 4669, 799, 259, 799, 4669, 27994]
    assert b["transient"] == 67183
    assert b["first_hit_mean"] == "260339/2"
    assert (1 - np.sqrt(5) / 3) / (2 * 27994) > 4.54e-6
    assert (1 - np.sqrt(5) / 3) / (14 * 27994) > 0.64e-6
    swaps, d = c.e.projection()
    eye = np.eye(5)
    o = eye - np.outer(d, d)
    p = (eye - swaps[2]) / 2
    u = eye - (1 + 1j) * p
    assert abs(d @ p @ d - 1 / 3) < 1e-13
    np.testing.assert_allclose(
        np.linalg.eigvalsh(o + u.conj().T @ o @ u),
        [1 - np.sqrt(5) / 3, 1 + np.sqrt(5) / 3, 2, 2, 2],
        atol=1e-13,
        rtol=0,
    )


def test_rank_four_at_the_visits():
    # On every sharp binary layout the preceding seat is rank 3 or a non-C.
    s = np.array(list(combinations(range(12), 6)))
    for side in (s, 11 - s[:, ::-1]):
        for i in range(7):
            j = 2 + i
            at = side[:, 3] == j + 1
            meeting = (side[:, 2] == j) & at
            reverse = ~np.any(side == j, axis=1) & at
            np.testing.assert_array_equal(meeting | reverse, at)
            if i == 0:
                assert not reverse.any()
    # All incoming electric writes including L adjacent to C.
    w, _, _, cuts = c.e.m.sector(12)[0]
    assert np.max(abs(cuts)) == 6
    assert cuts.min() == -6
