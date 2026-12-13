"""Independent finite tests of the one-receiver argument."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import remote
from .reach import matrices


def test_receipt_and_irreducibility():
    r = json.loads(Path(remote.__file__).with_suffix(".json").read_bytes())
    check(remote.read(), r)
    _, _, k, _ = matrices()
    # Start with the full electric operator, no reduction to a face basis.
    f = (k * r["scale"]).charpoly().as_poly()
    x = f.gens[0]
    p = 331
    h = f.exquo(sp.Poly(x**79, x)).set_modulus(p)
    assert [int(z) % p for z in h.all_coeffs()] == r["polynomial"]
    # Frobenius criterion by modular powering. The prime divisors of 26 are 2 and 13.
    t = sp.Poly(x, x, modulus=p)
    w = t
    for i in range(1, 27):
        z = w
        for digit in bin(p)[3:]:
            w = (w * w).rem(h)
            if digit == "1":
                w = (w * z).rem(h)
        if i in (2, 13):
            assert (w - t).gcd(h).degree() == 0
    assert w == t


def test_first_signal_by_free_field_propagation():
    c, _, k, _ = matrices()
    u = sp.zeros(k.rows)
    v = k
    seen = set()
    counts = []
    for _ in range(5):
        active = {
            (i, j) for i in range(k.rows) for j in range(k.rows) if i != j and v[i, j]
        }
        counts.append(len(active - seen))
        seen.update(active)
        u, v = v, 2 * v - k * v - u
    assert counts == [1524, 3816, 3822, 926, 12]
    assert all(k[i, i] and k[j, j] for i, j in seen)
    for edge, d in zip(remote.PATCH, [2, 3], strict=True):
        i, j = c.index[6, 20], c.index[edge]
        assert all((k**n)[i, j] == 0 for n in range(d))
        assert (k**d)[i, j] != 0


def test_commutator_slope_at_an_exact_word_resonance():
    # Two oscillators. U is unnecessary. Compute both commutators that U would
    # have to intertwine directly from H. Keep matrix elements far from the cutoff.
    def bracket(a, b):
        return a @ b - b @ a

    def block(a, b, c):
        return np.kron(a, np.kron(b, c))

    n = 7
    eye, Iw = np.eye(n), np.eye(2)
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    q, t = (a + a.T) / np.sqrt(2), 1j * (a - a.T) / np.sqrt(2)
    P = np.diag([0.0, 1.0])
    J = block(P, eye, eye)
    for cross in (0.2, 0):
        k = np.array([[0.5, cross], [cross, 2 / 3]])
        root = np.linalg.cholesky(k)
        s = np.sqrt(np.linalg.eigvalsh(k - k @ k / 4)[0])
        v = s / 2 * np.array([[0, -1j], [1j, 0]])
        h = block(v, eye, eye)
        x = np.array([block(Iw, q, eye), block(Iw, eye, q)])
        prev = np.array([block(Iw, t, eye), block(Iw, eye, t)])
        y = np.einsum("ij,jab->iab", root, x)
        ell = np.einsum("ij,jab->iab", root, x - prev)
        e = y.copy()
        e[0] += J
        for z, b in zip(e, ell, strict=True):
            h += 0.5 * (z @ z - (z @ b + b @ z) / 2)
        for z in x - prev:
            h += 0.5 * z @ z

        def pair(observable):
            first = 1j * bracket(h, observable)
            second = 1j * bracket(h, first)
            return bracket(first, second)

        free = e[1] - k[1, 0] * e[0] - k[1, 1] * e[1] + ell[1]
        # Only the once-advanced reading has an unbounded (linear) part.
        marked = -cross * 1j * bracket(v, P)
        offset = (-1.5 * k + 0.5 * k @ k)[1, 0] * P
        slope = (
            0.5j
            * block(bracket(offset + marked, bracket(P, marked)), eye, eye)
            @ (2 * y[0] - ell[0])
        )
        vacuum = np.array([0, n * n])
        one = vacuum + n
        ix = np.ix_(one, vacuum)
        np.testing.assert_allclose(pair(e[1])[ix], 0, atol=2e-12, rtol=0)
        np.testing.assert_allclose(pair(free)[ix], slope[ix], atol=2e-12, rtol=0)
        assert bool(np.linalg.norm(slope[ix]) > 1e-6) == bool(cross)


def test_distinct_offsets_and_cancellation():
    rng = np.random.default_rng(20)
    for m in (2, 3, 8):
        d = np.diag(rng.normal(size=m))
        z = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
        b = z + z.conj().T
        c = b + np.diag(rng.normal(size=m))
        a = d @ b - b @ d
        assert np.linalg.norm(a) > 0.01
        np.testing.assert_allclose(
            np.trace(d @ (c @ a - a @ c)),
            -(np.linalg.norm(a) ** 2),
            atol=1e-12,
            rtol=1e-13,
        )
