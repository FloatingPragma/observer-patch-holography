"""Other calculations with Fock amplitudes and classical occupancy probabilities."""

from itertools import product
from math import comb, factorial, sqrt, exp
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_04.paired_receiver import (
    reference as rec,
)


def cells(n, groups=2):
    # n incoming quanta in one rail, number of occupied equiprobable bins.
    return np.array(
        [
            comb(groups, k)
            * sum(
                (-1) ** (k - j) * comb(k, j) * (j / groups) ** n for j in range(k + 1)
            )
            for k in range(groups + 1)
        ]
    )


def test_sector_weights():
    for n, m in product(range(25), repeat=2):
        p = np.outer(cells(n), cells(m))
        same = float(n * m == 0)
        expected = 0 if n + m == 0 else (2 * same - 1) * (2 ** (3 - n - m) - 1)
        assert abs(rec.score(p) - expected) < 1e-12
        r = cells(n, 4)
        lo = r[1] - r[2] / 3
        assert lo - 1e-12 <= float(n == 1) <= lo + r[3:].sum() / 3 + 1e-12
        if n >= 2:
            assert r[2:].sum() >= 0.75
        if n >= 3:
            assert r[3:].sum() >= 0.375


def histogram(signal, ref):
    # Expand the two input creation polynomials in both output rails.
    z = np.zeros((len(signal) + len(ref),) * 2, complex)
    for n, x in enumerate(signal):
        for m, y in enumerate(ref):
            for i, j in product(range(n + 1), range(m + 1)):
                k = i + j
                h = n + m - k
                z[k, h] += (
                    x
                    * y
                    * (-1) ** (m - j)
                    * comb(n, i)
                    * comb(m, j)
                    * sqrt(
                        factorial(k)
                        * factorial(h)
                        / (2 ** (n + m) * factorial(n) * factorial(m))
                    )
                )
    np.testing.assert_allclose(np.linalg.norm(z), 1, atol=1e-12)
    return sum(
        abs(z[n, m]) ** 2 * np.outer(cells(n), cells(m)) for n, m in zip(*np.nonzero(z))
    )


def one(z):
    return sum(abs(x) ** 2 * cells(n, 4) for n, x in enumerate(z))


def test_coherent_number_inputs():
    # Includes 0 vs 2 coherences and relative phase changes.
    rng = np.random.default_rng(141)

    def random_amplitudes():
        x = 0.12 * (rng.standard_normal(5) + 1j * rng.standard_normal(5))
        x[1] += 1
        return x / np.linalg.norm(x)

    for _ in range(50):
        a, b = random_amplitudes(), random_amplitudes()
        c = histogram(a, b)
        lo, hi = rec.hom_bounds(c, one(b), one(a), eps=0.0)
        assert lo - 1e-12 <= abs(a[1]) ** 2 <= hi + 1e-12


def test_closed_form_pair_vs_occupation():
    a = 0.145 + 0.013j
    b = a * np.exp(0.89j)
    s = np.array([abs(a) ** 2])
    L = np.array([a.conjugate() * b])

    def coeffs(z):
        return np.array([z**k / sqrt(factorial(k)) for k in range(12)])

    z = coeffs(a) - coeffs(b)
    z /= np.linalg.norm(z)
    np.testing.assert_allclose(rec.personal(s, L)[:, 0], one(z), atol=2e-12, rtol=0)
    for theta in [0, 0.21, 1.9, np.pi]:
        u = np.exp(1j * theta)
        H = [[x.conjugate() * y * u * np.ones(1) for y in (a, b)] for x in (a, b)]
        pred = rec.pair_hist(s, L, H)[:, :, 0]
        np.testing.assert_allclose(
            pred, histogram(z, z * u ** np.arange(len(z))), atol=2e-12, rtol=0
        )


def test_sharp_dark_from_occupation():
    # Explicit loss environments and twelve phase settings, arbitrary
    # occupation of an orthogonal mode and coherence across 12 quanta.
    rng = np.random.default_rng(137)
    for _ in range(16):
        z = 0.05 * (rng.standard_normal((16, 4)) + 1j * rng.standard_normal((16, 4)))
        z[1, 0] += 1
        z /= np.linalg.norm(z)
        t = 0.44
        phases = np.exp(2j * np.pi * np.arange(12) / 12) * sqrt(t)
        p = np.zeros(12)
        atten = 0.0
        for j, k in np.ndindex(z.shape):
            atten += abs(z[j, k]) ** 2 / 2 ** (j + k)
            amps = sum(
                z[n, k]
                * sqrt(comb(n, j) / (2 ** (n + k) * factorial(n - j)))
                * phases ** (n - j)
                for n in range(j, len(z))
            )
            p += np.abs(amps) ** 2 * exp(-t)
        lo, hi = rec.sharp_bounds(p.mean(), exp(-t), atten, abs(z[0, 0]) ** 2, eps=0.0)
        assert lo <= abs(z[1, 0]) ** 2 <= hi


def test_receipt():
    data = json.loads((rec.HERE / "result.json").read_text())
    assert data["rates"]["contacts"] == 8974
    assert data["rates"]["nonbridge"] == 8605
    for c in data["levels"]:
        for method in ("sharp", "pair"):
            r = c[method]
            assert r["matched"]["pass94"] == c["launching"]
            assert r["1"]["reject94"] == 0
            assert max(r["controls_upper"].values()) < 0.027
            for n in ["13", "150", "151", "1024"]:
                assert r[n]["reject94"] == c["launching"]
                if method == "pair":
                    assert r[n]["any_phase"]["max_principal_directions_squared"] < 0.94
        assert c["pair"]["matched"]["any_phase"]["min_low"] > 0.9446


def test_sharp_histories_are_registered():
    for left, right, current in [(5, 4, 3), (4, 5, -3)]:
        x = rec.src.swap_term(left, right, 0)
        y = rec.src.swap_term(x.left, x.right, x.flux)
        assert (x.flux, y.flux) == (current, 0)
        assert (y.left, y.right) == (left, right)
        assert x.amplitude == y.amplitude == 1
