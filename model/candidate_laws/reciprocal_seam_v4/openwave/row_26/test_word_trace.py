"""Exact permutation and independent record checks for the first matching."""

import json
from math import log, pi

import numpy as np

from . import word_trace as m
from .history_check import compare


def test_exact_placements():
    # Reorder the 243 sharp inputs explicitly. Each pair preparation is
    # (I−S)/162. For a real symmetric launch, the cross commutator of two
    # real symmetric signs has zero expectation. Average identity and swap.
    digits = np.arange(243).reshape((3,) * 5)
    eye = np.eye(243, dtype=np.int64)
    sw = [digits.swapaxes(i, i + 1).ravel() for i in range(4)]
    twice = [eye - eye[s] for s in sw]
    effects = [twice[0], twice[2]]
    for a, b in [(0, 1), (2, 1), (2, 3), (None, 3)]:
        e = twice[b]
        effects.append(e if a is None else e[np.ix_(sw[a], sw[a])] + e)
    values = np.einsum("aij,bji->ab", twice, effects)
    denom = 324 * np.array([1, 1, 2, 2, 2, 1])
    # Slots in order p1, p3, x, y, z, w. Units 1/30 above the clock.
    excess = np.array(
        [
            [20, 0, 0, 0, 0, 0],
            [0, 0, 10, 10, 0, 0],
            [0, 20, 0, 0, 0, 0],
            [0, 0, 0, 0, 10, 20],
        ]
    )
    assert np.array_equal(30 * values, (10 + excess) * denom)
    # The four integrated rows have independent columns E,F,S.
    # Fixing a,b,c in aE+bF+cS to the active sum gives a=−c=1/4, b=0.
    matrix = np.array([[60, 0, -20], [40, 0, 40], [40, 0, -40], [60, -20, 60]])
    assert np.array_equal(matrix @ [1, 0, -1], 4 * excess[:, :2].sum(axis=1))
    assert np.cross(matrix[1], matrix[2]) @ matrix[3] != 0


def test_pressure_and_errors():
    # Recover the complete stress from just two score vectors via the
    # inactive boundary, checking the identity on the six slot directions.
    p, r, x, y, z, w = np.eye(6)
    q = np.array([2 * p, p + 2 * x, r + 2 * y, r + 2 * z, 2 * w])
    qp = np.array([2 * p, p + 2 * y, r + 2 * x, r + 2 * w, 2 * z])
    e, f, s = np.stack(
        [m.recover(a, b) for a, b in zip(q.T, qp.T, strict=True)], axis=-1
    )
    assert np.array_equal(e[0] / 2 + e[3] - e[4], p + r)
    assert np.array_equal(f, np.array([p * 0, x - y, x - y, z - w, z - w]))
    assert np.array_equal(e - s, 2 * np.array([p, p, r, r, p * 0]))
    # q is recovered from differences at two frequencies per probe.
    assert abs(m.s.r.f.EARLY).sum(axis=0).max() * 8 <= 56
    # For odd_3 and the equal mixture of odd_2 and odd_4 the residual
    # at site 3 is 5+10u+25u², strictly positive for all real u.
    assert 10**2 < 4 * 5 * 25


def test_measured_contrasts():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        ("first", "repeat", "area", "frame_change", "entropy", "action", "E", "F", "S"),
    )
    assert data["metric_stress"] is None
    rows = data["cases"]
    for k, e, f, s in [
        ("high", [4, 6, 6, 6, 4], [0] * 5, [0, 2, 2, 2, 4]),
        ("odd_1", [40, 20, 0, 0, 0], [0] * 5, [0, -20, 0, 0, 0]),
        ("odd_3", [0, 0, 20, 20, 0], [0] * 5, [0, 0, -20, -20, 0]),
        ("inactive", [0, 10, 10, 15, 15], [0, 0, 0, -5, -5], [0, 10, 10, 15, 15]),
        ("opposite", [8, 12, 2, 2, 8], [0] * 5, [0, 4, 14, 14, 8]),
    ]:
        fac = 90 if k == "opposite" else 30
        for name, expected in [("E", e), ("F", f), ("S", s)]:
            assert rows[k][name] == m.pack(np.array(expected) / fac)
    for key in ("odd_2", "odd_4", "inactive"):
        assert rows[key]["frame_change"] == rows[key]["entropy"] == 0
    for key in ("odd_1", "odd_3"):
        assert rows[key]["entropy"] == m.pack(log(2) / 6)
        assert sum(rows[key]["area"]) == 5 * sum(rows["high"]["area"])
    assert rows["opposite"]["entropy"] == m.pack(-log(2) / 180)
    assert rows["opposite"]["action"] == m.pack(-pi / 90)
