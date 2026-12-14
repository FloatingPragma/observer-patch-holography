"""Exact overlap and positivity, independent marginal and sign checks."""

from fractions import Fraction as F
import json
from math import factorial, sqrt

import numpy as np
from scipy.linalg import expm

from . import edge_coherence as m


def test_exact_mixed_axes_on_27():
    # Six times each projector keeps products dyadic.
    eye = np.eye(27)
    grid = np.arange(27).reshape((3,) * 3)
    u, v = [eye[grid.swapaxes(j, j + 1).ravel()] for j in (0, 1)]
    sym = eye + u + v + u @ v + v @ u + u @ v @ u
    alt = eye - u - v + u @ v + v @ u - u @ v @ u
    mix = 6 * eye - sym - alt
    assert [np.trace(t) for t in (sym, alt, mix)] == [60, 6, 96]
    for first in [0, 1]:
        a, h, k = m.triple(first)
        x = 6 * h - 5 * alt - 2.5 * mix
        y = 6 * k - 7 * alt - 3.5 * mix
        for p in [sym, alt]:
            assert not (p @ x).any() and not (p @ y).any()
        assert np.trace(x) == np.trace(y) == 0
        assert np.array_equal(x @ x, 6 * mix)
        assert np.array_equal(y @ y, 10.5 * mix)
        assert np.array_equal(x @ y + y @ x, 15 * mix)
        b = m.triple(1 - first)[0]
        f = (eye - (1 + 1j) * b) @ (eye - (1 + 1j) * a)
        assert np.array_equal(24 * f, 4 * (sym - alt) - 2 * y - 3j * mix)
        assert np.trace(a @ x) == 12
        assert np.trace(a @ y) == 24


def test_rigorous_positive_floor():
    # Rational bracket for the input gain, from test_patch_charge.
    bounds = F(".5500725326") * 2 / 7, F(".5500725327") * 2 / 7

    def series(t, n):
        assert 0 < t < 1
        return sum((-t) ** j / factorial(j) for j in range(n + 1))

    low, high, alt = [
        (series(t * bounds[1], 13), series(t * bounds[0], 14))
        for t in (F(3, 2), F(7, 2), 5)
    ]
    r0 = 4 * (low[0] - high[1]) / 5
    r1 = 4 * (low[1] - high[0]) / 5
    a0, a1 = alt[0] + r0, alt[1] + r1
    b0 = (2 * (low[0] + high[0]) - 4 * a1) / 3
    b1 = (2 * (low[1] + high[1]) - 4 * a0) / 3
    assert 0 < r0 < r1 and 0 < b0 < b1 and a1 + r1 < 1
    z = 10 + 8 * (low[1] + high[1]) + alt[1]
    assert a0 / 9 > F(".03222") > F(".00150") * z
    assert (a0 / 9 - F(".03222")) ** 2 > (r1**2 + b1**2) / 25
    assert 3 * (low[0] - high[1]) / (5 * z) > F(".00597")


def test_all_six_reductions_and_held_control():
    data = m.read()
    assert data == json.loads(m.OUT.read_bytes())
    assert len(data["rows"]) == 6
    g, z, rho, _ = m.prepare()
    assert np.linalg.eigvalsh(rho)[0] > 0.00150
    lo, hi = np.exp(-g * np.array([1.5, 3.5]))
    lift = (lo - hi) * sqrt(7) / 5
    spectrum = np.r_[
        np.ones(10),
        np.repeat((lo + hi) / 2 + lift, 8),
        np.repeat((lo + hi) / 2 - lift, 8),
        np.exp(-5 * g),
    ]
    initial = rho
    for phase in (0, 1):
        for j in range(3):
            row = data["rows"][phase * 3 + j]
            odd, h, k = m.triple((phase + j) % 2)
            part = m.o.region(rho, j, 3)
            # Build the coherent triple independently from M's spectral resolution.
            _, basis = np.linalg.eigh(k)
            expected = (basis * spectrum) @ basis.conj().T / z
            assert np.linalg.norm(part - expected) < 1e-13
            # Dephase only the four branch labels, retaining all degeneracies.
            vals, v = np.linalg.eigh(h)
            masked = v.conj().T @ part @ v
            blank = v @ (masked * (abs(vals[:, None] - vals) < 0.1)) @ v.conj().T
            assert np.linalg.norm(blank - expm(-g * h) / z) < 1e-13
            assert np.linalg.norm(h @ part - part @ h) > 0.01
            assert np.trace(odd @ (blank - part)).real > 0.00597
            assert row["after_mark"] - row["current_odd"] > m.UNIT * 0.00597
            assert row["lost_purity"] > 0
        # Independently apply the native turns by swapping holder indices.
        for j in (phase, phase + 2):
            ix = np.arange(243).reshape((3,) * 5).swapaxes(j, j + 1).ravel()
            left = rho + 1j * rho[ix]
            rho = (left - 1j * left[:, ix]) / 2
    assert np.linalg.norm(rho - initial) < 1e-13
