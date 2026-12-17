"""Verify the signed input, rows, spectral propagation and motion independently."""

from itertools import product
from math import pi, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam import electric

from . import seam_drive as d
from . import seam_drive_band as band
from .test_motion import same, saved


def test_receipts():
    same(saved("seam_drive"), d.make())
    same(saved("seam_drive_band"), band.make())
    for p in d.make()["pilots"]:
        for v in p["teams"].values():
            assert v["smallest_abs_sine"] > 0.14
            assert v["held_max_error"] < 1e-12
            assert v["held_error_without_early_launch"] > 0.48
            assert v["max_complex_error_against_continuum"] < (
                6.0e-5 if p["m"] == 32768 else 0.024
            )


def test_native_lottery_and_cumulants():
    for pair, sgn in [((6, 0), 1), ((0, 6), -1)]:
        raw = electric.repair_terms(*pair)
        assert {t.flux for t in raw} == {0, sgn * 3}
        for j in range(1, 5):
            assert (
                abs(
                    sum(float(abs(x.amplitude) ** 2) * x.flux**j for x in raw)
                    - 0.5 * (sgn * 3) ** j
                )
                < 1e-12
            )

    # Independent exact expectation, retaining every outcome of six attempts.
    rng = np.random.default_rng(1762)
    w = rng.normal(size=(6, 5)) + 1j * rng.normal(size=(6, 5))
    idx = np.array(list(product(range(5), repeat=4)))
    cumulant = -2 * np.prod(w[:, idx], axis=2).sum(axis=0)
    theory = band.ordered(w.sum(axis=0), w.T @ w, cumulant, idx)
    all_attempts = np.array(list(product((0.0, 2.0), repeat=6))) @ w
    assert (
        np.max(abs(theory - np.prod(all_attempts[:, idx], axis=2).mean(axis=0))) < 1e-10
    )


def test_direct_finite_writes():
    # No row kernel. Sum both dual endpoints, then diagonalise one symplectic
    # transfer on the measured position and magnetic variables.
    m = 64
    g, h, r, rows = d.programme()
    h = np.vstack((h[r <= 2], -h[r <= 2]))
    n = d.SIDE * m * m
    a = d.CELL / n
    w = 2 * pi * h / n
    tick = a * d.sky.C0 / 3
    pairs, quartets, freq, traces = band.response(m)
    assert len(pairs) == 6 and len(quartets) == 1602
    for j, copy in product(range(3), range(2)):
        single = []
        for pt, counts in zip(g, rows[j], strict=True):
            for k, c in enumerate(np.rint(counts / (3 * sqrt(a))).astype(int)):
                for q in range(abs(c)):
                    for start in (64 + 6 * q, -65 - 6 * q):
                        owner = pt * m * m
                        owner[k] += start
                        owner[1 - k] += 7 * (j + copy * 3)
                        other = owner.copy()
                        other[k] += 1
                        single.append(
                            np.sign(c)
                            * 1.5
                            * (np.exp(-1j * (w @ owner)) - np.exp(-1j * (w @ other)))
                        )
        lam = np.sum(
            abs(1 - np.exp(1j * np.column_stack((w, w[:, 0] - w[:, 1])))) ** 2, axis=1
        )
        out = []
        for i, x in enumerate(lam):
            matrix = np.array([[1 - x / 9, 1 / 3], [-x / 3, 1]])
            v, z = np.linalg.eig(matrix)
            for k, y in enumerate(v):
                if y.imag > 0:
                    continue
                assert abs(freq[i] + np.angle(y) / tick) < 1e-10
                coef = z[0, k] * np.linalg.inv(z)[k, 0]
                power = round(d.DELAY / tick) if j == 2 else 0
                out.append(
                    np.array(single)[:, i]
                    * coef
                    * y**power
                    / x
                    * d.GAIN
                    * a**1.5
                    / band.AREA
                )
        table = np.array(out)
        table = np.vstack(
            [
                table,
                table.reshape(2, -1, table.shape[-1])[::-1].reshape(table.shape).conj(),
            ]
        )
        one, two, four = traces[j, copy]
        assert np.max(abs(one - table.sum(axis=1))) < 1e-11
        assert np.max(abs(two - table @ table.T)) < 1e-15
        assert (
            np.max(abs(four + 2 * np.prod(table[quartets], axis=1).sum(axis=1))) < 1e-21
        )


def test_cancellation_and_signed_controls():
    for sample in band.make()["cases"]:
        a, b = sample["positive"], sample["negative"]
        assert a["oriented_difference"] > 0.71 and b["oriented_difference"] < -0.71
        if sample["m"] == 64:
            assert abs(a["orientation"] - sample["using_mean_only"]) > 0.018
        if sample["m"] == 32768:
            assert (
                abs(a["orientation"] - 1) < 0.00043
                and abs(b["orientation"] + 1) < 0.00043
            )
    u, v = d.radial(0.5)
    assert np.allclose(d.patch_mean(-u, -v), d.patch_mean(u, v))
    assert abs(d.patch_mean(u, v, flip=4)[0] - d.patch_mean(u, v)[0]) > 0.1
    for t in (0.0, 0.1, 0.5, 0.75, 1.0, 1.5):
        u, v = d.radial(t)
        for s in (1, -1):
            a, b = 2 * pi**2 * d.patch_mean(u, s * v)
            assert abs(a - d.forecast(t, 0, s)) < 1e-11
            assert abs(b - 2 * (1j * s / (1 + 1j * t) ** 4).real) < 1e-11
    for v in d.trials():
        assert v["worst_held_error"] < 1e-10
        assert v["worst_control_with_square_only"] > 0.4999


def test_integrated_stress():
    # Compute the angular and radial moments directly instead of using the
    # direction assigned in trials(). Include the physical radial measure.
    r, w = np.polynomial.legendre.leggauss(80)
    x, g = np.polynomial.legendre.leggauss(27)
    r = (r + 1) * 17
    for s in (-1, 0, 1):
        energy = (17 * w * np.exp(-2 * r) * r**2) @ (1 + s * np.outer(r, x)) ** 2
        assert abs((energy @ (g * x)) / (energy @ g) - s / 2) < 1.0e-12
