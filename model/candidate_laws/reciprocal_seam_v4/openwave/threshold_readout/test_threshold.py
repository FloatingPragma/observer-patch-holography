"""Independent analytic pair visits and the finite spectroscopy readout."""

from itertools import product
import json
from math import pi, sqrt, cos, sin
from pathlib import Path

import numpy as np

from ...runner import check
from . import threshold as t


DATA = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def visit(psi, j, shift):
    # Price-free common phase stripped. Middle visit has unequal diagonals.
    g = pi / 4
    d = 4 * shift / 108
    if j == 1:
        r = np.hypot(g, d)
        stay = cos(r) + 1j * d * sin(r) / r
        hop = 1j * g * sin(r) / r
        a, b = psi[1], psi[2]
        psi[1], psi[2] = np.exp(-1j * g) * np.array(
            [stay * a + hop * b, hop * a + stay.conjugate() * b]
        )
        psi[0] *= np.exp(1j * d)
        psi[3] *= np.exp(-1j * d)
    else:
        for i, k in ((0, 1), (2, 3)):
            h = psi[i] + psi[k]
            q = -1j * (psi[i] - psi[k])
            psi[i], psi[k] = np.exp((1 - i) * 1j * d) * np.array([h + q, h - q]) / 2


def history(v, shift=0):
    psi = np.asarray(v, complex).copy()
    for _ in range(13):
        yield abs(psi) ** 2
        for j in (1, 0):
            visit(psi, j, shift)


def test_records():
    check(t.read(False), DATA)
    for j, k in product(range(3), range(2)):
        sign = np.array([-1 if i <= j else 1 for i in range(4)])
        v = (1 + (-1) ** k * 1j * sign) / sqrt(8)
        p = DATA["held"]["charge_probabilities"][j][k]
        np.testing.assert_allclose(list(history(v))[:12], p, atol=1e-13, rtol=0)
    sharp = np.eye(4)[0]
    mid = np.array([-1, 1, 1, -1])
    off = DATA["detuned"]
    actual = np.array(off["sharp_and_middle"])
    np.testing.assert_allclose(
        np.array(list(history(sharp)))[:12, 0], DATA["sharp_return"], atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        np.array(list(history(sharp, 1)))[:, 0], actual[:, 0], atol=1e-13, rtol=0
    )
    for i, sign in enumerate((1, -1)):
        p = np.array(list(history((1 + sign * 1j * mid) / sqrt(8), 1)))
        np.testing.assert_allclose(
            p[:, 1:3].sum(axis=1), actual[:, i + 1], atol=1e-13, rtol=0
        )
    for key, factor in (("transfer", 1), ("doubled_price_control", 2)):
        d = 4 * factor / 108
        w = np.hypot(pi / 4, d)
        assert abs((pi / 4 * sin(w) / w) ** 2 - DATA["middle_shift"][key]) < 1e-14


def test_spectrum():
    values = np.array(DATA["held"]["normalized"])
    weights = np.array(DATA["prediction"]["relative_weights"])
    # Swapping first and last frequencies is invisible at every odd stop.
    swapped = np.sin(np.outer(np.arange(12), [5, 3, 1]) * pi / 6) @ weights.T
    np.testing.assert_allclose(swapped[1::2], values[1::2], atol=1e-13, rtol=0)
    assert abs(swapped[2, 0] - values[2, 0]) > 1.41
    assert abs(DATA["sharp_cosine"][0] - (1 + 1 / sqrt(3)) / 8) < 1e-13
    for j in range(6):
        phasor = np.exp(1j * pi * np.arange(j + 1) / 6)
        assert (
            np.min((phasor * np.exp(-1j * pi * j / 12)).real)
            >= cos(pi * j / 12) - 1e-14
        )
    assert max(DATA["delayed_first"]["6"]) < 1e-13


def test_independent_onset():
    # Infer frequencies from sharp-only calibration. Isolate the lowest pair
    # by annihilating every other harmonic and DC with a real polynomial.
    rec = DATA["detuned"]
    sharp, p, q = np.array(rec["sharp_and_middle"]).T
    f, _ = t.recover_sharp(sharp)
    poly = np.array([-1.0, 1.0])
    for w in f[1:]:
        poly = np.convolve(poly, [1.0, -2 * cos(w), 1.0])
    a = np.array([(p - q)[i : i + len(poly)] @ poly for i in (0, 1)])
    b = np.exp(1j * f[0] * np.arange(len(poly))) @ poly
    z = b * np.array([1, np.exp(1j * f[0])])
    amp = np.linalg.solve(np.c_[z.imag, z.real], a)
    np.testing.assert_allclose(amp, [0.00253799437, -0.00054522195], atol=1e-8, rtol=0)
