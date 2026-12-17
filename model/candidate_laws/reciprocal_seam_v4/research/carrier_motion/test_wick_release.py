"""Release tests using charge matrices, a local face walk and all pairs."""

from math import asin, cos, pi, sin, sqrt, tan

import numpy as np
from scipy.linalg import expm

from . import wick_release as app
from .test_motion import same, saved


def test_receipt():
    report = app.make()
    same(report, saved("wick_release"))
    assert report["sampling_risk"] < 7e-40
    assert abs(np.diff(report["PK"])[0]) < 6e-12
    for i, row in enumerate(report["rows"]):
        assert row["held_gap"] < 4.34e-8 < row["tol"] < 2.1e-7
        assert max(row["clip_error"]) < 8e-19
        assert min(row["controls"].values()) > 2.2e-5
        assert 0.0017 < 2**i * row["displacement_variance"] < 0.0021
        assert row["free_variance"] > 11.39
        assert abs(row["mixed_term"]) < 6e-7
    assert abs(report["limit_estimate"] - report["rows"][-1]["observed"][0]) < 1.4e-5


def test_continuous_residence():
    # Matrix exponentials of the unreduced sector Hamiltonian
    # pay the electric price and leave both outcomes available.
    x, w = np.polynomial.legendre.leggauss(24)
    for f in (-12.0, -0.5, 0.0, 5.25, 72.0):
        h = pi / 4 * np.array([[1, -1], [-1, 1]]) + np.diag([f * f, (f + 1) ** 2]) / 108

        def project(t, h=h):
            row = expm(-1j * h * t)[1]
            return row.conj() * row[0]

        n = project(1.0)
        t = (
            sum(weight * project((1 + u) / 2) for u, weight in zip(x, w, strict=True))
            / 2
        )
        q = app.occupation(f)
        assert max(abs(np.array([n[0], t[0], n[1], t[1]]) - q)) < 2e-14
        assert abs(np.vdot(n, n) - n[0]) < 2e-14


def symbol(x):
    return 6 * x - sum(
        np.roll(x, d, axis=(0, 1))
        for d in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
    )


def test_direct_late_walk():
    # Evolve the curl, inverting the symbol only in the final detector.
    row = saved("wick_release_signs")["rows"][0]
    report = saved("wick_release")["rows"][0]
    n = row["side"]
    p, t = report["gaussian"]
    charge = np.zeros((n, n))
    charge[0, ::8] = 1
    charge[1, ::8] = -1

    def propagate(stop):
        x = p * charge
        y = x - t * symbol(charge) / 9
        for _ in range(1, stop):
            x, y = y, 2 * y - x - symbol(y) / 9
        return y

    assert not propagate(row["delay"])[n // 2 - 2 : n // 2 + 2].any()
    a = propagate(row["stop"] + row["delay"])
    b = np.roll(propagate(row["stop"]), n // 2, axis=0)
    w = np.sin(2 * pi * (0.5 - np.arange(n)) / n)[:, None]
    gain = app.GAIN * (app.SIDE / n) ** 1.5 / (8 * sin(pi / n) ** 2)
    values = [gain * (w * f).sum() for f in [a - b, a + b, -b]]
    assert np.max(abs(np.array(values) - report["exact"])) < 1e-14


def test_direct_noise():
    row = saved("wick_release_signs")["rows"][0]
    report = saved("wick_release")["rows"][0]
    n = row["side"]
    k = 2 * pi * np.arange(n) / n
    x = k[:, None]
    lam = 6 - 2 * (np.cos(x) + np.cos(k) + np.cos(x - k))
    lam[0, 0] = 1
    theta = np.arccos(1 - lam / 18)
    weights = 3 * abs(1 - np.exp(1j * x)) ** 2 / (np.sin(theta) * n**2)
    v = weights.sum()
    assert abs(v - report["V"]) < 1e-13
    h = 2 * asin(sqrt(8) * sin(pi / n) / 6)
    grid, w = app.gaussian(14)
    q = sqrt(v) * grid
    p, t, u, r = app.occupation(q)
    spots = []
    total = 0.0
    for z, y0 in [(0, row["delay"]), (n // 2, 0)]:
        sign = 1 if z == 0 else -1
        b = -2 * tan(h / 2) * sin((row["stop"] + y0) * h)
        a = cos((row["stop"] + y0) * h) - b / 2
        for j in range(0, n, 8):
            spots.append((z, j, y0, sign, a, b))
    for i, (z, j, y0, s, a, b) in enumerate(spots):
        q0 = a * p + b * t
        total += w @ ((q0 - w @ q0) ** 2 + abs(a * u + b * r) ** 2)
        for zz, jj, y1, ss, c, d in spots[:i]:
            corr = (
                s
                * ss
                * (
                    weights
                    * np.exp(1j * ((z - zz) * x + (j - jj) * k + (y0 - y1) * theta))
                ).sum()
                / v
            )
            assert abs(corr.imag) < 1e-13
            rho = corr.real
            m, l, *_ = app.occupation(q[:, None] * rho + q * sqrt(1 - rho * rho))
            total += 2 * (w * (q0 - w @ q0)) @ (c * m + d * l) @ w
    gain = app.GAIN * (app.SIDE / n) ** 1.5 / (4 * sin(pi / n))
    assert abs(total * gain * gain - report["displacement_variance"]) < 1e-14


def test_holdout_is_not_input():
    receipt = saved("wick_release_signs")
    row = receipt["rows"][0]
    row["field"].reverse()
    reversed_read = app.read(row, receipt["trials"])
    same(reversed_read["predicted"], saved("wick_release")["rows"][0]["predicted"])
    assert reversed_read["held_gap"] > 0.07
