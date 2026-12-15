"""Cross-check with the fringe detector and shuffled order labels."""

from fractions import Fraction as F
import json

import numpy as np
import pytest
import sympy as s

from . import position_work as q


def test_ordered_arms():
    data = json.loads(q.OUT.read_bytes())
    assert data == q.report()
    assert data["centre"] == 1557804352
    wave = json.loads((q.BASE / "gap_fringe.json").read_bytes())
    assert wave["manifest"] == data["manifest"] and wave["scale"] == data["scale"]
    assert wave["stops"] == [12, 13, 14]
    ref = json.loads((q.BASE / "gap_gradient.json").read_bytes())
    for row, direction in zip(data["branches"], (1, -1), strict=True):
        idx = row["minority"] - 1
        f = np.array(row["joint"])
        c = np.array(row["weak_centre"])
        # The two terminal settings each include the centre. Their sum
        # counts accepted centre reports twice and other addresses once.
        for stop in wave["N"]:
            accept = sum(np.array(y["accepted"]) for y in stop[idx])
            np.testing.assert_allclose(accept - f, c, rtol=0, atol=2)
        for stroke in ref["N"]["strokes"]:
            take = stroke["minority"][idx]
            assert take["frequency"] == row["joint"]
            assert take["weak_centre"] == row["weak_centre"]
            # Incoming and outgoing fields are (2,1) or (-1,-2).
            q1, q2 = (2, 1) if direction == 1 else (-1, -2)
            assert take["stroke_units"][1] == stroke["shift"] * (q1 * q1 - q2 * q2)
        assert row["shift_units"] == 27 * direction
        np.testing.assert_allclose(
            (f - c) / (3 * f) - c / f, row["centre_over_e"], rtol=0, atol=5e-10
        )


def test_matched_difference_and_shuffled_control():
    first, last = json.loads(q.OUT.read_bytes())["branches"]
    f, c, g, d = [q.form(x[y]) for x in (first, last) for y in ("joint", "weak_centre")]
    assert all(x > 0 for x in q.minors(q.witness(f, c, g, d) - s.eye(4) * 2 / 10**9))
    # Independent complex amplitudes, including both Y and general phase.
    for vec in [[1, 0], [0, 1], [1, 1], [1, 1j], [1, -0.3 + 0.6j]]:
        v = np.array(vec) / np.linalg.norm(vec)

        def value(m, u):
            return (u.conj() @ np.array(m, complex) @ u).real

        a, b, h, k = [value(m, v) for m in (f, c, g, d)]
        diff = (a - 4 * b) / (3 * a) - (h - 4 * k) / (3 * h)
        assert (a - 4 * b) / (3 * a) > 0.131 > (h - 4 * k) / (3 * h)
        assert diff > 0.07
        assert value(q.witness(f, c, g, d), np.kron(v, v)) == pytest.approx(
            a * h * (diff - 0.07), abs=1e-20
        )
        # Randomly reassign first/last among those two answers. Same overall
        # centre and work histograms, zero conditional charge difference.
        p = (b + k) / (a + h)
        assert a * p + h * p == pytest.approx(b + k)
        assert (a - 4 * a * p) / (3 * a) == pytest.approx((h - 4 * h * p) / (3 * h))
    with pytest.raises(ValueError):
        q.certify(q.witness(g, d, f, c), 0)


def test_last_order_visibility():
    wave = json.loads((q.BASE / "gap_fringe.json").read_bytes())
    last = wave["N"][0][2]
    for values, floor in ((last[0]["y"], 3.60e-6), (last[1]["x"], 1.57e-6)):
        a, b, c, d = np.array(values) / wave["scale"]
        mean = (a + b) / 2
        assert mean - np.linalg.norm([a - mean, c - mean, d - mean]) > floor > 4e-8


def test_resolution():
    # Include numerical reconstruction and additional absolute per-event-rate error.
    error = F(5, 10**8)
    f, g, c, d = [F(m, 100000) for m in (426, 523, 36, 127)]
    error_diff = F(4, 3) * error * (f + g + c + d + 2 * error) + F(7, 100) * error * (
        f + g + error
    )
    assert error_diff < F(8, 10**10) < F(2, 10**9)
    # If the extra allowance applies to each pilot, the second error is also amplified.
    error = F(8, 10**8)
    assert F(4, 3) * error * (f + g + c + d + 2 * error) + F(7, 100) * error * (
        f + g + error
    ) < F(125, 10**11)
    assert (F(1, 3) - F(131, 1000) + F(4, 3)) * error < F(2, 10**7)
