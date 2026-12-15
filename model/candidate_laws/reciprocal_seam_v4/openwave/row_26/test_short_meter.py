"""Interval discrimination and direct coherent extraction on all seven enrolled holders."""

import json
from math import prod

from flint import arb, arb_poly, ctx
import numpy as np

from . import short_meter as s
from .test_guide_support import exact, phases


def spectral():
    energy, z = phases()
    unit = exact(np.eye(7))
    f = exact(s.g.a.F)
    pop = []
    for i in range(1, 7):
        h = unit
        for j in range(7):
            if i != j:
                h = h * (f - unit * z[j]) / (z[i] - z[j])
        pop.append([h[k, k].real for k in range(3)])
    assert all(p > 0 for row in pop for p in row)
    return energy[1:], z[1:], list(zip(*pop, strict=True))


def test_identical_stationary_populations_on_each_type():
    f = s.g.a.F
    for k in range(4):
        w = np.diagonal(np.linalg.matrix_power(f, k))
        assert np.array_equal(w, w[[0, 1, 2, 1, 0, 0, 0]])


def test_leaf_threshold():
    with ctx.workprec(192):
        omega, z, (n, _, _) = spectral()
        x = [-(1 + r.real) / r.imag for r in z]  # cot(omega/2)
        den = [prod(x[i] - x[j] for j in range(6) if i != j) for i in range(6)]
        terms = [
            o * (1 + a * a) ** 3 / (4 * b * d)
            for o, a, b, d in zip(omega, x, n, den, strict=True)
        ]
        assert sum(terms) < -arb(127) / 100
        assert -sum(terms) > arb(24) / 1000 * sum(abs(a) for a in terms)
        # Degree four suffices. Interpolate independently of the linear solve.
        factors = [arb_poly([-a, 1]) for a in x]
        h = 32 * prod(factors)
        for i, a in enumerate(x):
            h += prod(f for j, f in enumerate(factors) if j != i) * (
                terms[i] * (1 + a * a)
            )
        p0 = arb(1)
        p1 = h[0]
        assert p1 > 11
        for j, limit in enumerate((1900, 177000, 1530000), 1):
            p0, p1 = p1, h[2 * j] * p1 - (h[2 * j - 1] / 2) ** 2 * p0
            assert p1 > limit


def test_polygon_separators_and_construction():
    with ctx.workprec(192):
        omega, z, (_, n_b, n_c) = spectral()

        def polygon(n, indices):
            return [
                (omega[i] / n[i]).sqrt()
                / abs(1 - z[i])
                / prod(abs(z[i] - z[j]) for j in indices if i != j)
                for i in indices
            ]

        for n, which, j, err in [(n_b, (0, 1, 2, 4, 5), 1, 7), (n_c, range(6), 2, 71)]:
            w = polygon(n, which)
            others = sum(w) - w[j]
            assert w[j] ** 2 * (100 - err) > others**2 * (100 + err)
        vals = polygon(n_b, range(6))
        t = sum(vals[i] for i in (0, 3, 4, 5))
        assert abs(vals[1] - vals[2]) < t < vals[1] + vals[2]


def test_click_probability_with_all_misses():
    assert json.loads(s.OUT.read_text()) == s.report()
    omega, modes, _ = s.g.still_map()
    f = s.g.a.F
    for site, d in enumerate(s.TIMES):
        taps, k, scale = s.trial(site)
        # Direct simulation of each literal swap into a fresh storage slot.
        w = np.eye(7 + d + 1, dtype=complex)[:, :7]
        for m in range(d + 1):
            if m:
                w[:7] = f @ w[:7]
            w[[site, 7 + m]] = w[[7 + m, site]]
        np.testing.assert_allclose(w[7:], taps, atol=1e-14)
        np.testing.assert_allclose(w.conj().T @ w, np.eye(7), atol=1e-14)
        np.testing.assert_allclose(k, k.conj().T, atol=1e-14)
        assert np.linalg.eigvalsh(k).min() > -1e-13
        assert np.linalg.eigvalsh(k).max() < 1 + 1e-13
        read = taps.conj().T @ k @ taps
        np.testing.assert_allclose(
            s.g.read(modes, read) * scale, omega, atol=2e-9, rtol=0
        )
        # Forgetting inter-slot phases breaks the zero on quiet.
        early = taps.conj().T @ np.diag(k.diagonal()) @ taps
        assert s.g.read(modes, early)[0] > 0.04
        assert np.linalg.norm(f @ read - read @ f) * scale > 3
