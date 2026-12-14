"""Independent continuation and phase checks on the existing transfer path."""

import json
from math import comb
import numpy as np

from . import stationary_action as a, phase_source as phase


def test_receipt_and_original_path():
    row = json.loads(a.OUT.read_bytes())
    assert a.read() == row
    assert row["mean_phase_over_pi"]["three"] == "1"
    assert row["certificate"]["off_identity_bound"] == "5820009/1048576"
    # At v=1 substitute x=1+w, y=-w in the new calculation.
    t, basis = a.transfer()
    old, order = a.action.traced(6)
    assert basis == order
    poly = np.zeros_like(old)
    for i, j in np.ndindex(7, 7):
        for k in range(i + 1):
            poly[j + k] += (-1) ** j * comb(i, k) * t[i, j]
    assert np.array_equal(poly, old)


def test_integral_on_reflected_balanced_colours():
    # Integrate on the 90 words of inventory (2,2,2). No use of new T(v,t).
    old, basis = a.action.traced(6)
    table = a.action.block(basis, 6)
    m = a.action.matrices(old, table)
    c = old.sum(1)

    def integral(points):
        nodes, weights = np.polynomial.legendre.leggauss(points)
        result = np.zeros_like(m[0])
        for w, weight in zip((nodes - 1) / 4, weights / 4, strict=True):
            p = w ** np.arange(len(c))
            dp = np.r_[0, np.arange(1, len(c)) * p[:-1]]
            t = (p @ m.reshape(len(c), -1)).reshape(90, 90)
            dt = (dp @ m.reshape(len(c), -1)).reshape(90, 90)
            result += weight * (
                np.linalg.solve(t, dt) - np.eye(90) * (dp @ c) / (p @ c)
            )
        return 0.5j * (result - result.conj().T)

    k = integral(48)
    np.testing.assert_allclose(k, integral(32), atol=1e-11, rtol=0)
    assert np.linalg.eigvalsh(k)[-1] > 2 * np.pi
    eye = np.eye(90)
    total = np.zeros_like(eye)
    for j in range(5):
        swap = list(range(6))
        swap[j], swap[j + 1] = swap[j + 1], swap[j]
        total += (eye - eye[table[basis.index(tuple(swap))]]) / 2
    reverse = eye[table[basis.index(tuple(reversed(range(6))))]]
    for sign in [1, -1]:
        rho = eye + sign * reverse
        rho /= np.trace(rho)
        assert abs(np.trace(rho @ (k - np.pi * total / 2))) < 1e-12


def test_sweep_stationarity_alone_fails():
    v = phase.modes()[:, 1]
    assert np.max(abs(phase.F @ v - np.exp(-1j * phase.PHASE[1]) * v)) < 1e-14
    data = phase.local(np.outer(v, v.conj()))
    active = sum(3 - 4 * x for x in data["repeat"])
    assert abs(data["recovered"] - phase.PHASE[1]) < 1e-12
    assert abs(np.pi * active / 2 - phase.PHASE[1]) > 0.01
