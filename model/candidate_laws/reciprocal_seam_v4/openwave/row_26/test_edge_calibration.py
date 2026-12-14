"""Independently compare the active visits, all three spectra and the exact witness."""

from fractions import Fraction as F
import json
from math import factorial

import numpy as np
from scipy.linalg import expm

from . import edge_calibration as e
from .history_check import compare


def test_certificate_and_rates():
    data = json.loads(e.OUT.read_bytes())
    compare(
        e.read(),
        data,
        (
            "table",
            "mean",
            "slopes",
            "first",
            "reference",
            "triple",
            "slope",
            "pair_gap",
            "eigenvalue_floor",
        ),
    )
    assert data["positive_minors"] == data["short"]["positive_minors"] == 58
    assert data["trace_scale"]["mean"] < -249900000
    trials = data["ends"]["trials"]
    assert trials["plus"]["repeats"] == [6875000000, 6875000000, 7187500000]
    assert trials["minus"]["repeats"] == [6875000000, 6875000000, 5937500000]
    assert (
        abs(
            trials["minus"]["slope"]
            - trials["plus"]["slope"]
            - data["compatible"]["gain"]
        )
        <= 1
    )
    assert (
        abs(
            2 * trials["marked"]["slope"]
            - trials["plus"]["slope"]
            - trials["minus"]["slope"]
        )
        <= 2
    )
    assert data["proper_area"] is data["proper_volume"] is None


def contacts(n):
    idx = np.arange(3**n).reshape((3,) * n)
    eye = np.eye(idx.size)
    p = np.array(
        [(eye - eye[idx.swapaxes(i, i + 1).ravel()]) / 2 for i in range(n - 1)]
    )
    return p, eye - (1 + 1j) * p


def test_forced_edge_weights_and_all_reductions():
    (a, b), (v, w) = contacts(3)
    c = v @ b @ v.conj().T
    assert np.array_equal(a + 2 * c, b + 2 * w.conj().T @ a @ w)
    assert np.linalg.matrix_rank(np.stack([a, b, c, np.eye(27)]).reshape(4, -1)) == 4
    h = 3 * a + 2 * b + 2 * v.conj().T @ b @ v
    flip = np.arange(27).reshape((3,) * 3).T.ravel()
    assert np.array_equal(v @ h @ v.conj().T, h[np.ix_(flip, flip)])
    assert np.allclose(
        np.linalg.eigvalsh(h), np.repeat(e.COST, e.RANK), rtol=0, atol=1e-13
    )
    _, turn = contacts(5)
    layers = turn[0] @ turn[2], turn[1] @ turn[3]
    g = 2 * e.src.o.patch.prepare()[0] / 7
    rho, margin = e.reference(g, layers)
    assert np.linalg.eigvalsh(rho).min() >= margin > 0.00079
    ref = expm(-g * h)
    ref /= np.trace(ref)
    before = rho
    for k, layer in enumerate(layers):
        for j in range(3):
            part = e.src.o.region(rho, j, 3)
            expected = ref if (j + k) % 2 == 0 else ref[np.ix_(flip, flip)]
            assert abs(part - expected).max() < 1e-14
        rho = layer @ rho @ layer.conj().T
    assert abs(rho - before).max() < 1e-14


def test_weighted_stops_direct():
    # Direct tables on coherent inputs independent of the polynomial in swaps.
    _, turn = contacts(5)
    layers = turn[0] @ turn[2], turn[1] @ turn[3]
    ids = [
        i
        for i, x in enumerate(np.ndindex((3,) * 5))
        if [x.count(k) for k in range(3)] == [2, 2, 1]
    ]
    coeff = np.arange(30) + (np.arange(30) ** 2 % 13) * 1j
    v = np.zeros(243, complex)
    v[ids] = coeff / np.linalg.norm(coeff)
    data = e.tables(np.outer(v, v.conj()), layers)
    for weights in ((1,) * 7, (3, 2, 0, 0, 5)):
        matrix, scale = e.integer_window(weights)
        y = v[ids]
        want = np.vdot(y, matrix @ y) / scale
        assert abs(want - np.dot(weights, e.witness(data[: len(weights)]))) < 1e-12


def test_positivity_and_cutoff_by_rationals():
    # The earlier root bracket for the supplied calibration and elementary
    # alternating sums bound each reference eigenweight before normalization.
    lo, hi = F("2.64575"), F("2.64576")
    assert lo**2 < 7 < hi**2
    g0, g1 = F(".15716"), F(".15717")
    assert g0 < 2 * F(".5500725326") / 7 < 2 * F(".5500725327") / 7 < g1

    def series(x, n):
        return sum(x**k / factorial(k) for k in range(n + 1))

    for a, b, x, y in [
        ((7 - hi) / 2, (7 - lo) / 2, F(".710"), F(".711")),
        ((7 + lo) / 2, (7 + hi) / 2, F(".468"), F(".469")),
        (7, 7, F(".332"), F(".334")),
    ]:
        assert x < series(-g1 * b, 13) < series(-g0 * a, 14) < y
    r, R = 2 * F(".241") / hi, 2 * F(".243") / lo
    alpha, A = F(".332") + r, F(".334") + R
    assert 1 - A - R > F(".29")
    bound = max(abs(2 * F("1.178") - 4 * A), abs(2 * F("1.180") - 4 * alpha)) / 3
    assert (alpha / 9 - F(".014")) ** 2 > (R**2 + bound**2) / 25
    # The common witness divided by L. Monotonicity in g and in 3 sqrt(7)/8.
    k = 3 * lo / 8
    assert (11 - 13 * k) / 2 + (11 + 13 * k) / 2 / series(lo, 12) + 3 / series(
        (7 + lo) / 2, 16
    ) < -F(".077")
