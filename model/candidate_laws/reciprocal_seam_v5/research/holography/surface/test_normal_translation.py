"""Independent checks on the projected Wick comparison."""

import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

from . import normal_translation as nt


def test_planar_moments_and_normalization():
    # Uniform energy fraction and a uniform relative angle for two
    # planar waves. The moment is a beta integral times a central binomial.
    from math import comb, factorial

    exact = nt.moment(9)
    for j, v in enumerate(exact[2]):
        assert v == Fraction(comb(2 * j, j) * factorial(j) ** 2, factorial(2 * j + 1))
        assert exact[4][j] == Fraction(3, 2 * j + 3)


def test_probe_normalization_and_sign():
    # Direct integration over total frequency instead of the two analytic
    # divided differences. Include a collinear reading with q=0.
    from scipy.integrate import quad_vec

    dx, dy, t, z, w = nt.PROBES[-1]

    def check(px, py):
        s = 1 - px**2 - py**2
        table = np.array([[px], [py], [s]])
        est = nt.compare(nt.PROBES[-1], table, table)

        def integrand(e):
            q = e * np.sqrt(s)
            f = e * np.exp(-e * (1 + 1j * (t - px * dx - py * dy)))
            return f * np.array(
                [
                    np.cos(z * q) * np.cos(w * q),
                    e**2 / 3 * z * w * np.sinc(z * q / np.pi) * np.sinc(w * q / np.pi),
                ]
            )

        direct = quad_vec(integrand, 0, np.inf, epsabs=1e-11)[0]
        np.testing.assert_allclose(est, direct, atol=1e-11, rtol=0)

    check(0.0, -1.0)
    check(0.25, 0.25)


def test_triple_obstruction_by_pairing():
    def contractions(sites):
        if not sites:
            return 1
        return sum(
            contractions(sites[1:j] + sites[j + 1 :])
            for j in range(1, len(sites))
            if sites[0] != sites[j]
        )

    assert contractions("AABBCC") == 8
    assert contractions("AAAABBCC") == 24
    assert contractions("AAAABB") == 0
    for n in (1, 16, 256):
        np.testing.assert_allclose(nt.higher(n), np.sqrt([8 / n, 108 / n]))


def test_stored_probes():
    saved = json.loads(Path(nt.__file__).with_suffix(".json").read_text())
    fresh = nt.run()
    assert fresh["angular_moments"] == saved["angular_moments"]
    for u, v in zip(fresh["quadrature"], saved["quadrature"], strict=True):
        assert u["samples_per_branch"] == v["samples_per_branch"]
        for name in ("real", "imaginary"):
            np.testing.assert_allclose(u[name], v[name], atol=1e-7)
    q = fresh["quadrature"][-1]
    assert q["max_error"] < 0.0002 and q["even_only_error"] > 0.34
    assert q["observer_difference"] < 0.0002
    # At fixed planar offset, equal settings and opposed settings differ.
    answers = np.array(q["real"])
    assert np.min(answers[:, 1] - answers[:, 2]) > 0.69
    for i, j in combinations((3, 4, 5), 2):
        assert np.max(abs(answers[:, i] - answers[:, j])) < 1e-4


def test_two_bands_distinguish_normal_generator():
    # L=1. The reference stays fixed while the first aperture translates.
    # A separate common translation checks stationarity in both models.
    from scipy.linalg import expm

    for q in (1.0, 2.0):
        c = np.diag([1 / q, q])
        for k in (1.0, (1 + q * q) / 2):
            g = k * np.array([[0.0, 1.0], [-q * q, 0.0]])
            shifted = expm(0.81 * g)
            np.testing.assert_allclose(shifted @ c @ shifted.T, c, atol=1e-13)

            def measured(z, g=g, c=c):
                return (expm(z * g) @ c)[0, 0] / c[0, 0]

            dz = 1e-4
            minus_second = (2 * measured(0) - measured(dz) - measured(-dz)) / dz**2
            np.testing.assert_allclose(
                minus_second, q**2 if k == 1 else 25.0, rtol=1e-7
            )
