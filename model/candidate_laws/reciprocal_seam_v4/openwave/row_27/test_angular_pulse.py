"""Ordered angular cancellation, local launch control and a finite clock margin."""

from fractions import Fraction as Q
from itertools import product
import json
from math import cosh, log, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import angular_pulse as a


def test_receipt_and_taps():
    assert a.report() == json.loads(a.OUT.read_bytes())
    data = a.guide.tapes(a.MAX)
    # Independent sign-pair calculation of 2 Im(E*D) with ordinary multiplication.
    e, d = (
        (2 * data[:, :2, 0] - 1).sum(1).T / sqrt(2),
        (2 * data[:, :, 1] - 1).transpose(0, 2, 1) @ np.array([0.5, 0.5, -0.5, -0.5]),
    )
    signal = 2 * (e[0] * d[:, 1] + e[1] * d[:, 0])
    np.testing.assert_allclose(
        signal, -(np.arange(len(signal)) == 1).astype(float), atol=1e-13, rtol=0
    )
    for r in range(1, 65):
        t, odd, elapsed = a.traces(data, np.ones(2 * r + 1) / (2 * r + 1))
        edge = (abs(t) == r) | (abs(t) == r + 1)
        np.testing.assert_allclose(
            (2 * r + 1) * odd, -np.sign(t) * edge, atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(
            (2 * r + 1) * elapsed, -(abs(t - 1) <= r).astype(float), atol=1e-12, rtol=0
        )


def test_inverse_and_blind_offsets():
    r = 64
    data = a.guide.tapes(a.MAX)
    original = np.ones(2 * r + 1) / (2 * r + 1)
    for source in range(-r, r + 1):
        t, odd, local = a.traces(data, np.eye(2 * r + 1)[source + r])
        np.testing.assert_allclose(
            odd, (t == source - 1).astype(float) - (t == source + 1), atol=1e-13
        )
        np.testing.assert_allclose(local, -(t == source + 1).astype(float), atol=1e-13)
        pos = odd[t > 0]
        inverse = [-pos[j::2].sum() for j in range(r + 1)]
        np.testing.assert_allclose(
            inverse, (np.arange(r + 1) == source).astype(float), atol=1e-12
        )
    t, y, _ = a.traces(data, original)
    moved = original.copy()
    for k in (2, -2):
        moved[r + k] = 0
        moved[r + k + np.sign(k)] *= 2
    _, z, _ = a.traces(data, moved)
    assert np.max(abs(z[(t > 0) & (t < r)])) > 0.0077
    for v in (y, z):
        assert abs(-v[t > 0].sum() - 2 / 129) < 1e-13
        assert abs(-v[t > 0] @ t[t > 0] - 1) < 1e-13
        np.testing.assert_allclose(v[t >= r], [-1 / 129, -1 / 129, 0], atol=1e-13)


def test_clock_windows_and_first_separation():
    d = log(2)
    for r in a.RADII:
        limits = a.clock_ranges(r)
        for name, rate in (
            ("static_Q", lambda u: 1 / cosh(d)),
            ("diamond_Q", lambda u: 1 / (cosh(d) + cosh(u))),
        ):
            qs = []
            for signs in product((-1, 1), repeat=3):
                times = [
                    d * (j + s / (2 * r + 1))
                    for j, s in zip((-1, 1, 3), signs, strict=True)
                ]
                x, y, z = times
                qs.append(quad(rate, x, y)[0] / quad(rate, y, z)[0])
            np.testing.assert_allclose(
                limits[name], [min(qs), max(qs)], atol=1e-9, rtol=0
            )

    def clears(r, h):
        def f(u):
            return (2 * u + 1) / (u + 2)

        return f(2 / h) ** (3 * r + 1) > f(8 * h) ** (r + 1)

    low = Q(108, 100)
    high = Q(10651, 10000)
    assert low**9 < 2 and not clears(4, low)
    assert high**11 > 2 and clears(5, high)


def test_precision_and_extent():
    eps = 1e-4
    assert (
        2 * ((4 + 4 * sqrt(2)) * eps + 16 * sqrt(2) * eps**2) + 0.001 < 0.003 < 1 / 258
    )
    with pytest.raises(ValueError):
        a.traces(a.guide.tapes(a.MAX - 1), np.ones(129) / 129)


def test_source_phase_control():
    # A pi phase on colour 2 across the E launch sites reverses just its
    # single-mark amplitude. The D preparation is unchanged.
    tape = a.guide.tapes(a.MAX)
    flipped = tape.copy()
    flipped[:, :, 0] = 1 - flipped[:, :, 0]
    original = a.guide.ordered(tape)
    contrast = original - a.guide.ordered(flipped)
    assert contrast[1].imag == pytest.approx(-1)
    assert contrast[2].imag == pytest.approx(0)
    assert contrast[2].real == pytest.approx(-0.25)
    t, pos, local = a.traces(tape, [1 / 129] * 129)
    i = int(np.flatnonzero(t == 1)[0])
    assert pos[i] == pytest.approx(0)
    assert local[i] == pytest.approx(-1 / 129)


def test_exact_lag_kernel():
    # Unnormalised launches and integer real/imaginary components. Each
    # half-turn layer accumulates a common denominator two in each pilot.
    size, at = a.guide.geometry(a.MAX)
    profiles = np.array([[1, 1, 0, 0], [1, 1, -1, -1]], dtype=object)
    v = np.zeros((size, 2, 2), dtype=object)
    v[at : at + 4, :, 0] = profiles.T
    for n in range(a.MAX + 1):
        (ex, ey), (dx, dy) = (profiles.T[:, :, None] * v[at : at + 4]).sum(axis=0)
        assert ex * dy + ey * dx == (-4 * 16**n if n == 1 else 0)
        if n == a.MAX:
            break
        for j in (0, 1):
            pair = v[j : size - j].reshape(-1, 2, 2, 2)
            x, y = pair[..., 0].copy(), pair[..., 1].copy()
            pair[..., 0] = x + y + (x - y)[:, ::-1]
            pair[..., 1] = y - x + (y + x)[:, ::-1]
