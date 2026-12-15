"""Physical two-colour updates, the disjoint receiver and the contact terms."""

from fractions import Fraction as F
import json
from math import comb

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import wedge_current as w


def test_exact_registered_turn_for_every_word():
    n = 8
    edges = [(i, i + 1) for shift in (0, 1) for i in range(shift, n - 1, 2)]
    s = Sector(
        edges, {i: 2 if i == 0 else 3 if i == 3 else 1 for i in range(n)}, [0] * (n - 1)
    )
    assert len(s.words) == n * (n - 1)
    i, j = zip(*[(x.index(2), x.index(3)) for x in s.words], strict=True)
    for shift, layer in enumerate(s.layers):
        gate = expm(-1j * s._generator(layer))
        for col in range(len(s.words)):
            start = np.zeros((n, n), complex)
            start[i[col], j[col]] = 1
            out = w.layer(start, shift)
            np.testing.assert_allclose(out[i, j], gate[:, col], atol=1e-13)


def test_receivers_and_exchange_control():
    out = w.read(16)
    for d in (2, 3):
        assert np.max(abs(out[:d, d - 1])) < 1e-13
        assert abs(out[d, d - 1] - 1j * (-1) ** (d + 1) / 2 ** (2 * d + 1)) < 1e-13
    assert abs(out[1, 0] + 5j / 8) < 1e-13
    other = w.read(4, parity=1)
    assert abs(other[1, 0] - (0.25 - 0.375j)) < 1e-13
    saved = json.loads(w.OUT.read_text())
    fresh = w.report()
    for name in ("adjacent", "reflected"):
        for field in ("return_real_imag", "plus_rates"):
            np.testing.assert_allclose(
                fresh[name][field], saved[name][field], atol=1e-13
            )
    for name in ("remote_2", "remote_3", "symmetric_control"):
        np.testing.assert_allclose(fresh[name], saved[name], atol=1e-13)


def test_moments_and_alias():
    # Exact identities for the finite remainders. No truncated tail used as zero.
    one = w.forecast(129)
    two = w.forecast(129, True)
    even = F(1)
    odd = F(-5, 8)
    alias = F(1)
    positive = F(0)
    for k in range(1, 65):
        c = F(comb(2 * k, k), 4**k)
        a, b = 2 * k - 1, 2 * k + 2
        tail = c**2 * F(2 * k + 1, b)
        even -= 2 * c**2 * (F(1, a) + F(1, b))
        odd -= c**2 * (F(2 * k, a**2) + F(2 * k + 1, b**2)) / 2
        alias -= 2 * c**2 * (F(1, a) - F(1, b))
        positive += 4 * c**2 / b
        assert even == 2 * tail
        assert odd == -1 + (tail + c**2 / b**2) / 2
        assert alias == even + positive
        section = slice(1, 2 * k + 2)
        for z, mass, moment, folded in (
            (one, even, odd, alias),
            (two, 2 * even, -2 + 3 * tail, 2 * alias),
        ):
            n = np.arange(1, 2 * k + 2)
            assert abs(1 + 2 * z[section].real.sum() - float(mass)) < 1e-13
            assert abs(n @ z[section].imag - float(moment)) < 1e-13
            assert abs(1 + 2 * (-1) ** n @ z[section].real - float(folded)) < 1e-13
    assert positive > F(1, 4)
