"""Check both sides of the ceiling distinction and the joint cap perturbations."""

from itertools import product
import json

import numpy as np

from . import area_reversal as m
from .test_cap_mix import entropy


def test_ceiling_stationarity_and_control():
    d = json.loads(m.OUT.read_bytes())
    assert m.read() == d
    assert d["measured_proper_area"] is d["measured_proper_volume"] is None
    rows = d["requirements"]
    assert [r["faces"] for r in rows] == [8, 12, 13]
    for row, sign in zip(rows, [-1, -1, 1], strict=True):
        x, y = row["source"]
        lo, hi = row["stationary_same_minus_opposite"]
        assert hi < 0 if sign < 0 else lo > 0
        # Every allowed derivative is positive. A constant reading fails.
        for a, b in product((-m.NUMERICAL, m.NUMERICAL), repeat=2):
            s, t = x + a, y + b
            assert min(s, t) > 0
            assert all(z < 0 for z in row["saturated_upper"])
            # One common strictly decreasing response passes both one-sided
            # inequalities. No common response can pass stationarity.
            assert max(s, t) < 10**7
            assert (
                abs(s - t) >= row["twice_shared_response_error_floor"] > 2 * m.RESIDUAL
            )
            for u, v in product((-m.RESIDUAL, m.RESIDUAL), repeat=2):
                assert lo <= (-s + u) - (-t + v) <= hi


def test_signed_derivative_on_all_three_caps():
    cm = m.caps.f.cm
    _, g, *_ = cm.chart_data()
    raw = json.loads(m.caps.OUT.read_bytes())
    sub = [cm.cap(g, ids) for ids in raw["faces"]]
    M = sub[-1]
    z, _ = m.caps.f.pulses(g)
    Q, R = np.linalg.qr(cm.symp(M).T)
    for col, sign in enumerate((1, -1), 2):
        d = z @ [1, sign]
        target = M @ d
        p = Q @ np.linalg.solve(R.T, target)
        b = np.linalg.lstsq(M - M @ Q @ Q.T, target, rcond=None)[0]
        b -= Q @ (Q.T @ b)
        np.testing.assert_allclose(cm.symp(M) @ b, 0, atol=1e-10)
        np.testing.assert_allclose(M @ b, target, atol=1e-10)
        assert 1 / (2 * (b @ b)) > 1e-6
        h = 1e-8
        changes = [cm.signed(p, b, t) for t in (-h, h)]
        for a, row in zip(sub, raw["slopes_millionths"], strict=True):
            v = a @ a.T / 2
            u = a @ d
            assert abs(u[-1]) < 1e-12
            values = []
            for t, change in zip((-h, h), changes, strict=True):
                y = a + a @ change
                observed = y @ y.T / 2
                np.testing.assert_allclose(
                    observed - v, t * np.outer(u, u), atol=1e-13, rtol=0
                )
                np.testing.assert_allclose(
                    cm.symp(y) @ y.T, cm.symp(a) @ a.T, atol=1e-13, rtol=0
                )
                values.append(entropy(observed))
            assert abs((values[1] - values[0]) / (2 * h) - row[col] * 1e-6) < 0.0001


def test_signed_means_ignore_the_sources():
    marks = m.marks
    _, g, *_ = marks.b.cap_mix.chart_data()
    c = marks.csr_matrix(g["curl"])
    lap = (c.T @ c).tocsr()

    def compare(shift):
        raw = marks.launch(lap, g["area"], marks.NEAR, shift)
        _, tags = marks.firsts(raw)
        return tags, (raw[22, 0] ** 2).mean()

    ref, power = compare(np.zeros(len(g["area"])))
    changes = []
    for sign in (1, -1):
        tags, observed = compare(g["curl"][[123, 171]].T @ [1, sign])
        np.testing.assert_allclose(tags, ref, atol=1e-12, rtol=0)
        changes.append(observed - power)
    assert changes[0] - changes[1] > 0.17
