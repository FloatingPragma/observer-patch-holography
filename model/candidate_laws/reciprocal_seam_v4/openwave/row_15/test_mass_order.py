"""Exact spectral contrast from two-sweep ports and branch-choice controls."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
import sympy as sp

SAVED = json.loads(Path(__file__).with_name("phase_price.json").read_bytes())
GAP = Q(312, 100000)


def test_two_sweep_character():
    # Integer matrices throughout, including the complex principal minors.
    unit = SAVED["unit"]
    assert unit == 10**7
    p, q = SAVED["sweep_ports"][1]
    assert all(
        type(v) is int and 0 <= v <= unit for a in (p, q) for row in a for v in row
    )
    block = sp.Matrix(
        6, 6, lambda i, j: 2 * p[i][j] - unit + sp.I * (2 * q[i][j] - unit)
    )
    z = (4 + 3 * sp.I) * block
    scaled = (z + z.H).expand()  # 10 * unit times the calibrated Hermitian part
    n = scaled[:3, :3] - 729300 * sp.eye(3)
    p = 416900 * sp.eye(3) - scaled[3:, 3:]
    for h in (n, p):
        assert h == h.H
        assert all(h[:i, :i].det() > 0 for i in (1, 2, 3))
    error = Q(3 * 3, unit)
    assert Q(729300 - 416900, 10 * unit) - 2 * error > GAP
    assert (800 * GAP - 2) * Q(31415, 10000) > Q(155, 100)


def test_common_cut_and_rounding():
    # Illustrate both constructions on a finite spectrum with a degeneracy
    # and a phase at zero. Held angles at a cut affect no integral.
    t = np.array([0.0, 0.1, 0.1, 2.6, 3.9, 6.25])
    diff = np.array([0.25, 0.125, 0.0, -0.25, -0.25, 0.125])
    z = (4 + 3j) / 5
    f = (z * np.exp(-2j * t)).real
    assert diff @ f > GAP
    tau = 2 * np.pi
    cuts = np.unique(np.r_[t, tau])
    lo, hi = cuts[:-1], cuts[1:]
    lift = t + tau * (t < ((lo + hi) / 2)[:, None])
    np.testing.assert_allclose(
        np.exp(-1j * lift), np.tile(np.exp(-1j * t), (len(lo), 1)), atol=1e-14, rtol=0
    )
    assert np.min(lift) >= 0 and max(np.ptp(lift, axis=1)) < tau
    for s in (1, -1):
        # Integrate 1 + s Re(i z exp(-2ia)) on each constant interval.
        weights = (
            hi - lo + s * (z * (np.exp(-2j * lo) - np.exp(-2j * hi)) / 2).real
        ) / tau
        assert min(weights) >= 0 and abs(sum(weights) - 1) < 1e-14
        means = lift @ diff
        assert abs(weights @ means - s * (diff @ f) / 2) < 1e-14
        assert np.max(s * means) > float(GAP) / 2
        target = np.pi + 800 * np.pi * (1 + s * f)
        k = t + tau * np.floor((target - t) / tau + 0.5)
        assert np.min(k) >= 0 and np.max(abs(k - target)) <= np.pi
        assert k[1] == k[2] and s * k @ diff > 1.55
        np.testing.assert_allclose(np.exp(-1j * k), np.exp(-1j * t), atol=2e-12, rtol=0)


def test_duration_across_sweeps():
    from ..row_13.work import swap
    from .calibrated import contact, e

    chart = e.m.route(12, False)
    assert SAVED["manifest_sha256"] == e.m.source(False)[0]["manifest_sha256"]
    layers = chart["layers"]
    assert layers == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    data, spaces, ids = e.m.sector(12)
    v, price, _, _ = e.setup(data, spaces, ids)
    x = v[:, :, [0, 3]]  # N_A, P_A
    swaps, _ = e.projection()
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]

    def scaled(y, d):
        # Numerical derivative check only. The actual tests use unit visits.
        for layer in layers:
            y *= np.exp(-1j * d * price / 108)[:, None, None]
            for k in layer:
                gate = contact(k, data, price, swaps, d * np.pi / 4, d / 108)
                for col in range(2):
                    gate(y[:, :, col])
        return y

    h = 1e-5
    assert 4 * price.max() / 108 + 11 * np.pi / 2 < 27
    sums = []
    for _ in range(2):
        slope = (scaled(x.copy(), 1 + h) - scaled(x.copy(), 1 - h)) / (2 * h)
        total = np.zeros(2)
        for layer in layers:
            # Separate copies stopped just before this visit.
            total += price @ np.sum(abs(x) ** 2, axis=1) / 108
            for k in layer:
                delta = x - swap(data[0], x, k, swaps)
                total += np.pi / 8 * np.sum(abs(delta) ** 2, axis=(0, 1))
            x *= phase
            for k in layer:
                gates[k](x)
        check = -np.sum(x.conj() * slope, axis=(0, 1)).imag
        np.testing.assert_allclose(total, check, atol=1e-6, rtol=0)
        sums.append(total)
    np.testing.assert_allclose(
        sums,
        [[13.07356465, 13.02051968], [13.65762674, 13.65651355]],
        atol=5.1e-9,
        rtol=0,
    )
    first, second = sums
    assert (first[0] - first[1]) - (second[0] - second[1]) > 0.05193
