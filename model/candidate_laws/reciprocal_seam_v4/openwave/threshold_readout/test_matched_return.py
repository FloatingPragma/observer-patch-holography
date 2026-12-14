"""Use charged line signs and one ordinary transfer to forecast the held tests."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import matched_return as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
REPORTS = DATA["reports"]
UNIT = DATA["unit"]


def test_replay():
    m.verify(m.read(), DATA)


def test_raw_sign_prediction_and_visible_conditioning():
    raw = Path(m.c.__file__).with_suffix(".json").read_bytes()
    assert sha256(raw).hexdigest() == DATA["charged_ports_sha256"]
    old = json.loads(raw)
    assert old["targets"] == DATA["targets"] == ["closest", "least_duration"]
    assert DATA["settings"] == ["booked", "native", "conditioned"]
    booked, native, alt = np.array(REPORTS["first"]) / UNIT
    p = native / booked
    assert booked > 0.069 and abs(p - 0.499698076) < 1e-9
    expected = []
    for i, item in enumerate(old["positive"]["lines"]):
        s = np.array(item["signs"]) / old["unit"]
        z = (s[..., 0] - s[..., 1]).sum(axis=-1) @ [1, 1j]
        assert abs(-np.angle(z[1] / z[0]) - [-0.001375839, 0.012760746][i]) < 2e-9
        expected.append(abs(z[0]) ** 2)
    assert 30 < expected[1] / expected[0] < 31
    a, b, changed = np.array(REPORTS["even"]) * 2 / UNIT - 1
    assert np.max(abs(a - expected)) < 2e-12
    assert np.max(abs(b - p * np.asarray(expected))) < 2e-12
    assert np.max(abs(b / a - p)) < 2e-7
    assert np.min(abs(changed - (alt / booked) * a)) > 2.4e-6
    # Entire intervals over raw per-attempt absolute errors.
    eps = 1e-8
    assert (1 + p) * eps / (booked - eps) < 2.2e-7
    for v in (b, changed):
        lo = (v - 2 * eps) / (a + 2 * eps)
        hi = (v + 2 * eps) / (a - 2 * eps)
        assert np.max(np.maximum(hi - v / a, v / a - lo)) < 0.0046
        if v is b:
            assert (lo < p).all() and (hi > p).all()
        else:
            assert min(lo[:, 0]) > 0.53 and max(hi[:, 1]) < 0.14


def test_two_pass_phase_and_held_delay():
    booked, native, changed = np.array(REPORTS["first"]) / UNIT
    p = native / booked
    assert DATA["intermediate_sweeps"] == [0, 1, 6]
    for row in REPORTS["back"]:
        a, b, e = np.array(row["yes"]) / UNIT
        y, z = np.array(row["bright"]) / UNIT
        assert a > 0.012 and abs(b / a - p**2) < 1e-10
        assert abs(e - (changed / booked) ** 2 * a) > 0.00021
        contrast = (4 * y - a - b) / (2 * a)
        np.testing.assert_allclose(contrast, [0, p], atol=1e-10, rtol=0)
        assert (4 * z[0] - a - e) / (2 * a) < -0.06
        assert abs(b - (contrast @ contrast) * a) < 4e-12

        # Freeze p at its inferred value and bound the whole residual vector.
        def residual(rate, bright):
            return (1 + p) * rate + (p**2 + p) * a - 4 * p * bright

        err = 1e-8 * (1 + 6 * p + p**2)
        assert (residual(b, y[1]) + err) / (a - 1e-8) < 0.0019**2
        assert (residual(e, z[1]) - err) / (a + 1e-8) > 0.30**2


def test_arbitrary_incoming_and_unnormalized_return():
    g = m.s.Guide()
    apply, (book, native, alt) = m.visits(g)
    h = np.diag([0.0, 9 / 108]) + np.pi / 4 * np.array([[1, -1], [-1, 1]])
    u = expm(-1j * h)
    factors = u[1, 0], u[0, 1] * np.exp(1j / 12)
    assert abs(factors[0] * factors[1] - 1j * abs(u[1, 0]) ** 2) < 1e-14
    rng = np.random.default_rng(1037)
    n, p = [np.repeat(g.data[0][:, 9] == j, 5) for j in (4, 5)]
    for pick, take, ratio in ((n, p, factors[0]), (p, n, factors[1])):
        v = pick * (rng.normal(size=len(n)) + 1j * rng.normal(size=len(n)))
        v /= np.linalg.norm(v)
        x, y, z = [apply(v, gate) for gate in (book, native, alt)]
        for w in (x, y, z):
            assert abs(np.linalg.norm(w) - 1) < 2e-13
        assert np.linalg.norm(y[take] - ratio * x[take]) < 1e-13
        assert np.linalg.norm(z[take] - ratio * x[take]) > 0.01
