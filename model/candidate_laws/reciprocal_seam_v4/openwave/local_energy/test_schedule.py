"""Independent energy, finite displacement, readout rank and occupation checks."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
import sympy as sp

from ...runner import check
from ..joint_field.vacuum import G
from . import schedule as s
from .reach import matrices


def test_receipt():
    data = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    check(s.read(), data)
    assert data["signed_gain"] > 0.000030


def test_propagated_impulses():
    chart, _, k, _ = matrices()
    a, b = [chart.index[e] for e in s.PATCH]
    p, q = s.shifted(chart, k)
    k, p, q = [np.array(z, float).reshape(105, -1) for z in (k, p, q)]
    inverse = np.linalg.pinv(k, hermitian=True)

    def price(e, magnetic):
        return float(
            (e.T @ e + magnetic.T @ inverse @ magnetic - e.T @ magnetic).item()
        )

    def move(e, magnetic):
        return e + magnetic - k @ e, magnetic - k @ e

    rng = np.random.default_rng(142)
    for _ in range(5):
        e = rng.normal(size=p.shape)
        mag = k @ rng.normal(size=p.shape)
        plus = (e + p, mag + q)
        minus = (e - p, mag - q)
        diff = price(*plus) - price(*minus)
        for t, index in enumerate((a, b, a, b)):
            change, exposure = rng.normal(size=2)
            if not t:
                diff += 6 * 322 / 105705 * exposure

            def kick(state):
                u, v = move(*state)
                u[index] += 3 * change
                h = 3 * k[:, index, None] * exposure
                return u - h, v - h

            plus, minus = kick(plus), kick(minus)
            np.testing.assert_allclose(
                plus[0][[a, b]], minus[0][[a, b]], atol=2e-14, rtol=0
            )
            assert abs(price(*plus) - price(*minus) - diff) < 2e-11


def test_rank_via_free_recursion():
    chart, _, k, _ = matrices()
    # Assemble the reversed observation rows as linear forms on the two initial fields.
    ii = [chart.index[e] for e in s.PATCH]
    p = s.PRIME
    a = (976140 * k).applyfunc(lambda x: int(x) * pow(976140, -1, p) % p)
    prev = sp.eye(k.rows)[ii, :]
    curr = sp.zeros(2, k.rows)
    basis = [prev.T]
    for _ in range(13):
        basis.append((a * basis[-1]) % p)
    basis = sp.Matrix.hstack(*basis[1:])
    rows = [(prev * basis).row_join(curr * basis)]
    z = 2 * sp.eye(k.rows) - a
    for _ in range(25):
        prev, curr = (-curr) % p, (prev + curr * z) % p
        rows.append((prev * basis).row_join(curr * basis) % p)
    block = sp.Matrix.vstack(*rows)
    assert int(block.det(method="domain-ge")) % p == s.rank(chart, k)


def test_integrated_exchange_and_detuning():
    for d in (0.0, 0.25, 3.0, 30.0, 300.0):
        h = np.array([[-d, -G], [-G, d]])
        w = np.hypot(G, d)

        def prob(t):
            return abs(expm(-1j * t * h)[0, 1]) ** 2

        if d < 30:
            exposure = quad(prob, 0, 1, epsabs=1e-13)[0]
            assert (
                abs(exposure - (G / w) ** 2 * (1 - np.sinc(2 * w / np.pi)) / 2) < 1e-12
            )
        for t in (0.25, 0.723, 1.0):
            assert prob(t) <= G**2 / w**2 + 1e-12
            assert abs(prob(t) + abs(expm(-1j * t * h)[0, 0]) ** 2 - 1) < 1e-12
    assert abs((prob(1.0) - 2 * (G / w) ** 2 * (1 - np.sinc(2 * w / np.pi)) / 2)) < 1e-5


def test_magnetic_displacement_at_both_contacts():
    # A fresh free chart input, independent approximate one-mode impulse direction.
    c, _, k, _ = matrices()
    k = np.array(k, float)
    lam, vec = np.linalg.eigh(k)
    z = vec[:, -1]
    theta = np.arccos(1 - lam[-1] / 2)
    p = np.zeros_like(z)
    q = z
    for t in range(1, 25):
        q = q - k @ p
        p = p + q
        np.testing.assert_allclose(
            p, z * np.sin(t * theta) / np.sin(theta), rtol=0, atol=5e-14
        )
        assert all(abs(p[c.index[e]]) > 1e-9 for e in s.PATCH)
