"""Compare the stationary prediction to curvature and measured impulse sums."""

import json
from pathlib import Path

import numpy as np

from . import susceptibility as m
from ...runner import check

SAVED = json.loads(Path(m.__file__).with_name("susceptibility.json").read_bytes())


def test_replay_and_port_erasure():
    check(m.read(), SAVED)
    x, y, a, b = SAVED["trials"]
    assert 0.972 < x["held"] < 0.974 and 0.992 < a["held"] < 0.994
    assert 1.027 < y["held"] < 1.028 and 1.006 < b["held"] < 1.007
    for i, j in ((x, y), (a, b)):
        assert abs(i["rate"] * i["held"] + j["rate"] * j["held"] - 1) < 1e-11
        for trial in (i, j):
            r = np.array(trial["weighted_means"])
            val = 1 + 2 / 27 * np.array(SAVED["weights"]) @ (r[4:] - r[:4]) / 2
            assert abs(val - trial["predicted"]) < 6e-7


def test_stationary_curvature():
    chart = SAVED["chart"]
    steps, v, *_ = m.twins.spectrum(chart)
    _, fields = m.d.sector(chart, m.twins.ZERO)
    u = steps[-1]
    beta = 2 / 27
    theta = -np.angle(np.diag(v.conj().T @ u @ v)) % (2 * np.pi)
    for h in m.PROBES:
        s = fields @ h / 4
        assert np.max(s) - np.min(s) <= 4 and np.all(s == s.astype(int))

        # Only here interpolate the impulse and differentiate stationary phases.
        def angles(x):
            f = u * np.exp(-1j * beta * (x * s + x**2 / 2))
            return np.sort(-np.angle(np.linalg.eigvals(f)) % (2 * np.pi))

        a = 0.001
        curvature = (angles(a) + angles(-a) - 2 * theta) / (a * a)
        for z in m.SELECT:
            y = 1 + (z * np.exp(-1j * theta)).real
            g = m.forecast(SAVED["calibration"], h, z)
            assert abs(y @ curvature / y.sum() / beta - g) < 1e-6
        # Discarding which port passed restores the balanced mixture.
        rho = np.eye(15) / 15
        assert abs(m.summation(m.bank(chart, h, steps, s, rho), beta) - 1) < 1e-10


def test_precision():
    b = 2 / 27
    c = m.weights(b)
    freq = np.arange(1, 5)[:, None] * m.PULSES
    a = np.sin(freq * b)
    assert np.max(abs(a @ c - np.arange(1, 5))) < 1e-13
    assert np.linalg.norm(np.linalg.inv(a), 1) < 1.32 and np.linalg.norm(c, 1) < 6.24
    slope = np.linalg.solve(a, (freq * np.cos(freq * b)) @ c)
    assert np.linalg.norm(slope, 1) < 315
    assert abs(m.window().sum() - 508) < 1e-10
    s = np.sin(0.116 / 2)
    assert 4 * b / (s * (128 * s) ** 8) < 6e-7
    eps = 2e-8
    assert max(abs(np.array(SAVED["calibration"]["chi_interval"]) * 8 - b)) < eps
    delta = (315 * eps + 1.32 * 6.24 * 4 * (152 * eps) ** 2 / 2) / (
        1 - 1.32 * 380 * eps
    )
    assert (
        508 * (2 * ((b + eps) * delta + eps * 6.24) + (b + eps) * (6.24 + delta) * 1e-6)
        + 6e-7
        < 0.00085
    )
