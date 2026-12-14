"""Check the action identity off shell, the barrier and the held receiver."""

from fractions import Fraction as F
import json

import numpy as np

from . import crossing_action as c
from ...runner import check


def test_local_time_variation():
    # A periodic trial path deliberately off shell. Arbitrary local parameters.
    rng = np.random.default_rng(4739)
    q, p, t = rng.normal(size=(3, 5, 7))
    k = np.triu(rng.integers(0, 3, (7, 7)), 1)
    k = k + k.T
    m = 1 / rng.uniform(1, 4, size=7)
    h = 1 / 3

    def plus(x):
        return np.roll(x, -1, axis=0)

    def d(x):
        return x[:, None, :] - x[:, :, None]

    def both(x):
        return x[:, None, :] + x[:, :, None]

    def action(q, p):
        return (plus(p) * (plus(q) - q) - h * plus(p) ** 2 * m / 2).sum() - h * (
            k * d(q) ** 2
        ).sum() / 4

    dq = -m * (np.roll(t, 1, axis=0) * p + t * plus(p)) / 2
    dd = d(q) + d(plus(q))
    dp = np.roll(-(k * both(t) * dd).sum(2) / 4, 1, axis=0)
    derivative = (action(q + dq, p + dp) - action(q - dq, p - dp)) / 2
    e = p * plus(p) * m / 2 + (k * d(q) ** 2).sum(2) / 4
    j = h * k * dd * both(plus(p) * m) / 4
    assert np.max(abs(j + j.transpose(0, 2, 1))) < 1e-14
    assert abs(derivative - (t * (plus(e) - e - j.sum(2))).sum()) < 1e-12


def test_action_and_signs():
    record = json.loads(c.OUT.read_text())
    check(c.read(), record)
    assert record["hilbert_stress"] is record["proper_range"] is None
    _, g, *_ = c.f.cm.chart_data()
    v = g["curl"]
    assert np.flatnonzero(v[:, 7] * v[:, 47]).tolist() == [170, 175]
    assert v[170, 47] == v[175, 47] == 1
    for factor, case in [(1, "registered"), (2, "changed_drift")]:
        rr = record[case]
        u, w = F(factor, 21), F(1, 6)
        np.testing.assert_allclose(
            [a["gain"] for a in rr["calibrations"]],
            [float(u), float(w), 1 / 3, 1 / 3],
            atol=1e-14,
            rtol=0,
        )
        rows = rr["observations"]
        for name, (prob, size) in c.TRIALS.items():
            r = rows[name]
            np.testing.assert_allclose(
                r["moments"], [1, size**2, (2 * prob - 1) * size], atol=1e-12, rtol=0
            )
            a, b, _ = r["excess_squares"]
            assert (
                abs(r["current_47_to_7"] - float((w * w * b - u * u * a) / 2)) < 1e-13
            )
            # Full continuity on free shears, including the measured two-link cut.
            area = g["area"].copy()
            area[7] /= factor
            p = v[c.f.SEAMS].T @ np.array([[1, 1], [size, -size]])
            q = 0 * p

            def price(q, p):
                e = v @ q
                return (
                    p * (p - v.T @ e / 3) / (2 * area[:, None]) + abs(v.T) @ (e**2) / 4
                )

            for i in (1, 2):
                p1 = p - v.T @ (v @ q) / 3
                q1 = q + p1 / (3 * area[:, None])
                flow = (v @ (q + q1)) * (abs(v) @ (p1 / area[:, None])) / 12
                np.testing.assert_allclose(
                    price(q1, p1) - price(q, p), -v.T @ flow, atol=1e-13, rtol=0
                )
                value = flow[[170, 175]].sum(0) @ [prob, 1 - prob]
                assert abs(value - (0 if i == 1 else r["current_47_to_7"])) < 1e-13
                q, p = q1, p1
        assert rows["reverse"]["current_47_to_7"] < 0
        assert (rows["same"]["current_47_to_7"] > 0) == (factor == 1)
        expected = [float(((1 + 2 * u) / 9) ** 2), float(((1 + 2 * w) / 9) ** 2)]
        for pair in rr["echoes_blank_same_opposite"]:
            np.testing.assert_allclose(pair, expected, rtol=0, atol=1e-13)
        if factor == 1:
            tags = json.loads(c.clocks.OUT.read_text())["round_trips"]
            for pos, (i, j) in enumerate([(47, 41), (39, 7)]):
                assert all(
                    abs(row["signed_contrast"] - expected[pos]) < 1e-13
                    for row in tags
                    if {row["sender"], row["mirror"]} == {i, j}
                )


def test_entropies_and_sensitivity():
    saved = json.loads(c.f.OUT.read_text())
    rows = json.loads(c.OUT.read_text())["registered"]["observations"]
    for i, cap in enumerate(saved["caps"]):
        for label, expected in cap["predicted"].items():
            assert abs(rows[label]["launch_slopes"][i] - expected) < 3e-10
    # Unique coefficients of the three excess squares, holding gains fixed.
    functional = np.array(
        [cap["coefficients"] for cap in saved["caps"]]
    ) @ np.column_stack([c.recover(*x, 1 / 21, 1 / 6) for x in np.eye(3)])
    assert functional[1, 1] < -5.70 and functional[2, 1] < -3.71
    assert abs(functional[1:]).sum(axis=1).max() < 2500
    # Two sign choices for the cross moment, same powers and directed current.
    for y in ([2 / 3, 1 / 3], [0, 1]):
        a, b = y
        np.testing.assert_allclose([(a + b) ** 2, (2 * a - b) ** 2], [1, 1])
    alpha, beta, gamma = saved["caps"][1]["coefficients"]
    assert beta - (4 * alpha + beta + 2 * gamma) / 9 > 0.87
    # Each signed gain from two raw means. Four-mean echo uses twice the error.
    assert (1 + 1 / 3) * 1e-6 / (1 / 3 - 1e-6) < 4.1e-6
    assert (4.1e-6 * 6 / 9 + 2 * 2e-6 / 0.24) < 2e-5
    assert (2 / 189) > 4e-5
    # Bounds when gain and power errors occur together.
    for row in rows.values():
        r, s, z = row["excess_squares"]
        assert max(r, s) + 1e-7 < 0.112 and z + 1e-7 < 0.0031
    assert 0.047 < 1 / 21 - 4.1e-6 < 1 / 21 + 4.1e-6 < 0.048
    assert 0.166 < 1 / 6 - 4.1e-6 < 1 / 6 + 4.1e-6 < 0.167
    assert (
        0.112 / 0.166 + 0.167 * 0.112 / 0.047**2 + 0.0031 / (0.047**2 * 0.166)
    ) / 2 < 9
    assert (
        0.048 * 0.112 / 0.166**2 + 0.112 / 0.047 + 0.0031 / (0.047 * 0.166**2)
    ) / 2 < 2.5
    for cap in saved["caps"][1:]:
        a, b, g = cap["coefficients"]
        assert abs(18 * a - 36 * b + 9 * g) < 40
    assert 0.00025 + 40 * 11.5 * 4.1e-6 < 0.0022
    assert (0.167**2 + 0.096**2) * 1e-7 / 2 + 0.112 * (0.167 + 0.096) * 4.1e-6 < 1.3e-7
