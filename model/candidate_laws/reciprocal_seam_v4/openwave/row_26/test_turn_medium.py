"""Independent checks of charged wave coefficients and the radial derivative."""

import json
import numpy as np
from scipy.integrate import quad

from ...runner import check
from . import turn_medium as m

SAVED = json.loads(m.OUT.read_bytes())


def test_guide():
    check(m.report(), SAVED)
    assert SAVED["geometry_slopes"] is SAVED["clock_transfer"] is None
    for run in SAVED["runs"]:
        c, p = run["c"], run["p"]
        assert 0.99 < c < 1 and 0.49 < p < 0.51
        for row in run["rates"]:
            k = row["k"]
            for sig, r in zip((1, -1), row["pair"], strict=True):
                x, y = np.array(r["fringes"]) * 5 - 1
                assert abs(complex(x, y) - np.exp(1j * k * sig)) < 1e-11
                a = c - p * (1 - x)
                assert 0 < a < 1
                assert abs(np.cos(row["omega"]) - a) < 1e-11
                assert abs(row["v"] - p * abs(y) / np.sqrt(1 - a * a)) < 1e-10
        z = run["controls"]
        assert max(z["gains"]) < 35 and z["hold_gain"] < 1.08
        assert max(abs(x) for x in z["angle_shifts"][:3]) < 1e-10
        assert z["angle_shifts"][3] > 2.33


def test_hamiltonian():
    # Hold angular momentum fixed. Differentiate the full local energy at a
    # tangency independently of the four-column expression for L.
    r, f = 0.42, 0.94
    n, t, h = 0.12, 0.07, -0.19
    gap, transfer = -0.05, 0.03
    for run in SAVED["runs"]:
        c, p = run["c"], run["p"]

        def slope(k, sigma):
            vel = p * np.sin(k) / np.sin(np.arccos(c - p * (1 - np.cos(k))))

            def hamiltonian(x):
                local = k * r * np.exp(h * x) / (r + x)
                w = np.arccos(c + gap * x - (p + transfer * x) * (1 - np.cos(local)))
                return 0.7 * x + sigma * np.exp((n - t) * x) * w

            z = hamiltonian(1j * 1e-18)
            return sigma * r * f * z.imag / (1e-18 * k * vel)

        angles = np.array([(slope(k, 1) + slope(k, -1)) / 2 for k in m.PITCHES])
        a = m.design(m.PITCHES, c, p)
        measured = np.linalg.solve(a[:4], angles[:4])
        np.testing.assert_allclose(
            measured,
            [f * (1 - r * h), r * f * (n - t), -r * f * gap / p, r * f * transfer / p],
            rtol=0,
            atol=5e-12,
        )
        assert abs(np.dot(run["controls"]["predict"], angles[:4]) - angles[-1]) < 1e-12


def test_unique_comparison():
    # Independent quadrature for -u'' and a grid check of strict ordering.
    def h(x):
        return (np.arccos(x) - x * np.sqrt(1 - x * x)) / (1 - x * x) ** 1.5

    for x in (-0.97, -0.2, 0.3, 0.98):
        assert (
            abs(
                quad(lambda z: np.cosh(z) / (x + np.cosh(z)) ** 2, 0, 40, epsrel=1e-12)[
                    0
                ]
                - h(x)
            )
            < 1e-9
        )
    for run in SAVED["runs"]:
        c, p = run["c"], run["p"]
        x = np.linspace(-0.999, 0.999, 201)
        ratio = p * h(c - p + p * x) / h(x)
        assert np.all(np.diff(ratio) > 0)
        assert min(ratio) > 0 and max(ratio) < 0.52
