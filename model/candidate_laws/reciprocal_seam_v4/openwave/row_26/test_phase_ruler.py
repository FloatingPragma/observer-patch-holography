"""Independent transfer, a changed order with the same launch, and a dark control."""

import json
from math import asin, pi

import numpy as np

from . import phase_ruler as m
from ...runner import check

DATA = json.loads(m.OUT.read_bytes())


def test_same_endpoint_stops():
    check(m.run(), DATA)
    freq = m.FREQ[1]
    for trial in DATA["trials"].values():
        rates = np.array(trial["rates"])
        np.testing.assert_allclose(rates[:, :, 1], 1 / 3, atol=1e-13, rtol=0)
        a, b, c, d = [complex(x, y) for x, y in trial["carrier"]]
        assert abs(b / a - np.exp(1j * freq / 2)) < 1e-12
        assert abs(d / c - np.exp(-1j * freq / 2)) < 1e-12
        assert abs(trial["closed_phase"]) < 1e-12
        assert abs(rates[1, 1, 2] - rates[1, 1, 0]) < 1e-12
        assert abs(rates[3, 1, 2] - rates[3, 1, 0]) > 0.025
    assert DATA["measured_area_ratio"] is None


def test_projectors_and_receiver_order():
    eye = np.eye(27)
    idx = np.arange(27).reshape(3, 3, 3)
    a, b, r = [eye[idx.swapaxes(i, j).ravel()] for i, j in ((1, 2), (0, 1), (0, 2))]
    ga, gb = [(eye + 1j * s) / (1 + 1j) for s in (a, b)]
    t = r @ ga
    f = gb @ ga
    np.testing.assert_allclose(t @ t, f, rtol=0, atol=1e-14)
    start = np.diag(np.arange(27) // 9 == 0)
    end = np.diag(np.arange(27) % 3 == 0)
    np.testing.assert_allclose(t @ start @ t.conj().T, end, rtol=0, atol=1e-14)
    phases = [1, -np.exp(-0.5j * m.THETA), np.exp(-0.5j * m.FREQ[1]), 1j]
    p = [x * y for x, y in zip(m.c.d.branches(f), m.c.RANKS, strict=True)]
    p.append(eye - sum(p))
    for factor, projector in zip(phases, p, strict=True):
        np.testing.assert_allclose(
            t @ projector, factor * projector, rtol=0, atol=1e-13
        )
    assert np.linalg.norm(p[3] @ start @ p[0]) < 1e-13
    # Start the alternating schedule on the other visit.
    rho = (eye - p[3]) / 26
    reverse = m.trials(rho, ga @ gb, start, end)
    normal = np.array(DATA["trials"]["uniform"]["rates"][1])

    def delta(row):
        return (row[:, 2] - row[:, 0]) / 2

    assert abs(delta(reverse)[1]) > 0.012
    np.testing.assert_allclose(
        delta(reverse)[:-1], delta(normal)[1:], atol=1e-13, rtol=0
    )
    assert abs(m.line(reverse) / m.line(normal) - np.exp(-1j * m.FREQ[1])) < 1e-12
    dark = m.trials(eye / 27, f, start, end)
    np.testing.assert_allclose(dark, 1 / 3, atol=1e-13, rtol=0)


def test_angular_margin():
    x = m.design(range(m.STOPS))
    inverse = np.linalg.solve(x.T @ x, x.T)
    error = np.hypot(inverse[1], inverse[4]).sum() * m.ERROR
    assert error < 1.01e-6
    radius = 4 * sum(asin(1.01e-6 / a) for a in (0.01197, 0.00265))
    assert DATA["phase_difference_error"] < radius < 0.00187
    assert DATA["flight_difference_upper_if_direct"] < 2 * radius / m.FREQ[1] < 0.00163
    assert (2 * pi - radius) * 2 / m.FREQ[1] > 5
    bounds = DATA["flight_ratio_lower_if_geometric"]
    assert bounds["product"] > 1.00214
    assert bounds["reciprocal"] > 1.00483
