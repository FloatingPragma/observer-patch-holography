"""Independent polynomial switch checks and the pulse discrimination test."""

import json
from fractions import Fraction as F

import numpy as np
import pytest

from . import q_strokes as q


def test_replay():
    actual = q.report()
    assert json.loads(json.dumps(actual, default=str)) == json.loads(q.OUT.read_text())
    assert (
        actual["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert actual["AB"] == [1597177764, 1597177784]
    for rec in actual["pulses"].values():
        assert rec["baseline"]["costs"][0] == F(16, 108)
        assert rec["baseline"]["switches"][0] == F(16, 108)
        for k, n in (("same", F(1, 4)), ("shared", F(1, 12)), ("remote", F(0))):
            assert rec[k]["switches"] == [-n, 2 * n, -n]
            assert rec[k]["costs"] == [n, 0, 2 * n, n]
        assert rec["same"]["costs"][0] / q.q_load.qa.PHASE**2 == 9


def test_timing_independence_and_measurable_distinction():
    p, h, s, ids = q.q.apparatus()
    e = q.q.sharp(h, s, ids[0], False)
    ab, cd = s.edges[1:]
    g = p.chart
    _, settings = q.q_shape.design(g, q.q_shape.observed(g, h, s, ids))
    x = q.q_shape.turns(g, settings["shape"])
    for part in (F(1, 3), F(1, 2), F(3, 4)):
        assert q.contrast(g, e, ab, cd, part)["costs"] == [
            F(1, 12),
            0,
            F(1, 12) / (1 - part),
            F(1, 12),
        ]
        assert q.electric(g, e, ab, x, part)["switches"] == [
            0,
            F(29, 243) / (1 - part),
            -F(29, 243) / (1 - part),
        ]
    for part in (0, 1):
        with pytest.raises(ValueError):
            q.contrast(g, e, ab, cd, part)


def test_direct_current_costs_from_moments():
    s = q.report()["AD"]
    same = q.q_shape.report()
    for k in ("shape", "gain", "joint"):
        rates = same["settings"]

        def change(key, rates=rates):
            return (
                rates[key]["records"]["AD"]["detuning"]
                - rates["base"]["records"]["AD"]["detuning"]
            )

        obs = (change("shape") + 19 * change("gain")) / 3 if k == "joint" else change(k)
        assert obs == pytest.approx(float(s[k]["costs"][0]), abs=1e-14)
    assert s["gain"]["costs"] == [F(1, 9), F(2, 9), 8 * 18 * F(19, 162) / 108, F(1, 9)]
    assert s["joint"]["costs"] == [
        F(19, 27),
        F(38, 27),
        8 * 162 * F(65, 729) / 108,
        F(19, 27),
    ]
    assert s["shape"]["costs"] == [0, 0, 8 * F(29, 9) / 108, 0]


def test_two_shears_preserve_the_endpoint_and_bound_the_peak():
    from scipy.linalg import expm

    for s in (0.0, 0.5, 1.0, np.sqrt(4 / 3)):
        field = np.array([[1.0, -s / 2], [-s / 2, 1.0]])
        first = np.array([[0.0, 0.0], [-s, 0.0]])
        last = np.array([[0.0, s], [0.0, 0.0]])
        step = np.array([[1 - s * s, s], [-s, 1.0]])
        np.testing.assert_allclose(step.T @ field @ step, field, rtol=0, atol=1e-14)
        det = 1 - s * s / 4
        for part in (0.15, 0.5, 0.8):
            a = expm(part * (first / part))
            b = expm((1 - part) * (last / (1 - part)))
            np.testing.assert_allclose(b @ a, step, rtol=0, atol=1e-14)
            generators = [
                np.diag([1 / part, 0]),
                a.T @ np.diag([0, 1 / (1 - part)]) @ a,
            ]
            peaks = [
                max(np.linalg.eigvals(np.linalg.solve(field, m))) for m in generators
            ]
            np.testing.assert_allclose(
                peaks, [1 / (det * part), 1 / (det * (1 - part))], rtol=0, atol=3e-14
            )
            assert max(peaks) >= 2 / det - 1e-14
            if s > 0:
                assert not np.allclose(a @ b, step)
                assert not np.allclose(expm(first + last), step)
