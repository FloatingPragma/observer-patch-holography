"""Separate two-word evolution, parity tests and a radius-free rank certificate."""

from fractions import Fraction as F
from itertools import product
import json
from math import comb, cosh, log, sin, pi, hypot

from mpmath import iv
import numpy as np

from . import regions as r

SAVED = json.loads(r.OUT.read_text())
G = pi / 4
W = hypot(G, 1 / 216)
P = (G * sin(2 * W) / W) ** 2
A = (G * sin(W) / W) ** 2
Q = 2 * A * (1 - A)


def test_native_and_analytic_rates():
    assert json.loads(json.dumps(r.read())) == SAVED
    assert abs(SAVED["free_rate"] / r.UNIT - P) < 1e-12
    assert abs(SAVED["marked_rate"] / r.UNIT - Q) < 1e-12
    assert len(set(sum(SAVED["contacts"], []))) == 12


def test_conditional_records_and_observable():
    v = 1.5 * P + 0.5 * Q - 1
    u = (P - Q) / 2
    gain = 0.5 * log((1 + v) / (1 - v))
    assert abs(SAVED["log_weight"] / r.UNIT - gain) < 1e-11
    for result in SAVED["joins"]:
        n = result["receivers"]
        assert result["conditioned"] == [0, 0, 0]
        expected = u**3 * v if n >= 4 else 0
        assert abs(result["four_sign_derivative"] / r.UNIT - expected) < 1e-12
        for bits in product((-1, 1), repeat=n):
            y = np.array(bits)
            pooled = (((1 + v * y) / 2).prod() + ((1 - v * y) / 2).prod()) / 2
            assert (
                abs(pooled - (1 - v * v) ** (n / 2) * cosh(gain * y.sum()) / 2**n)
                < 1e-15
            )


def test_every_subset_missing_a_changed_site():
    x = r.signs(6)
    witness = SAVED["contacts"]
    banks = [
        {
            label: r.shared.trial(edge, high)
            for high, label in enumerate(("low", "high"))
        }
        for edge in witness
    ]
    arms = r.preparations(banks)
    for j, k in enumerate(r.ORDERS, 1):
        for i in range(k):
            cut = arms[:, j].reshape(2, 2**i, 2, -1).sum(axis=2)
            assert abs(cut).max() < 1e-14
        for single in x.T:
            assert abs(arms[:, j] @ single).max() < 1e-14
    assert np.max(abs(r.reduce_rows(arms, 3)[:, 2].mean(axis=0))) < 1e-14


def test_disjoint_radii_and_signs_at_finite_precision():
    # Enclose the entire rate box through the parity formula, without sampling.
    u0, g0 = SAVED["free_rate"], SAVED["marked_rate"]

    def interval(y):
        return iv.mpf([y - 10**6, y + 10**6]) / r.UNIT

    p, q = interval(u0), interval(g0)
    v = 1.5 * p + 0.5 * q - 1
    u = (p - q) / 2
    for row in SAVED["joins"]:
        n = row["receivers"]
        coeff = {k: iv.mpf(0) for k in range(2, n + 1, 2)}
        for bits in product((-1, 1), repeat=n):
            npos = sum(b > 0 for b in bits)
            rate = (
                (1 + v) ** npos * (1 - v) ** (n - npos)
                + (1 - v) ** npos * (1 + v) ** (n - npos)
            ) / 2 ** (n + 1)
            assert rate > 0.001
            for k in coeff:
                coeff[k] -= iv.log(rate) * int(np.prod(bits[:k])) / 2**n
        for (k, a), saved in zip(coeff.items(), row["even_coefficients"], strict=True):
            assert abs(a - saved / r.UNIT) < 2.2e-5

        for j, y in zip(r.ORDERS, row["pooled"], strict=True):
            expected = sum(
                comb(n - j, k - j) * v ** (k - j) * u**j * val
                for k, val in coeff.items()
                if k >= j
            )
            assert abs(expected - y / r.UNIT) < 2e-5


def test_rank_certificate_and_peak():
    rows = SAVED["joins"]
    peak = [F(a["pooled"][1], r.UNIT) for a in rows]
    assert peak[1] - max(peak[0], peak[2], peak[3]) > F(3, 10000)
    # Neumann criterion in the maximum row sum norm.
    m = np.array([a["pooled"] for a in rows[1:]], dtype=object)
    w = np.array(SAVED["inverse_rounded"], dtype=object)
    err = max(abs(r.UNIT * np.eye(3, dtype=object) - w @ m).sum(1))
    gain = max(abs(w).sum(1))
    assert F(err, r.UNIT) + 3 * F(35, 10**6) * gain < 1
    assert SAVED["physical_radius"] is None and SAVED["physical_mass"] is None
