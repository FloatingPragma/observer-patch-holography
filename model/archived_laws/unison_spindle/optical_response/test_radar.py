"""Check two interior continuations by independent angular and radial integration."""

import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.special import lpmv, roots_legendre

from . import ball, radar


def saved(name):
    return json.loads((Path(__file__).parent / (name + ".json")).read_bytes())


def skies():
    """Real angular functions by associated Legendre recurrence and azimuth."""
    z, weights = roots_legendre(18)
    phi = (np.arange(36) + 0.5) * np.pi / 18
    area = np.repeat(weights / 72, len(phi))
    cols = []
    for ell in range(5):
        for m in range(ell + 1):
            norm = np.sqrt((2 * ell + 1) * factorial(ell - m) / factorial(ell + m))
            factor = norm * lpmv(m, ell, z)
            if m:
                factor *= np.sqrt(2)
            cols.append(np.outer(factor, np.cos(m * phi)).ravel())
            if m:
                cols.append(np.outer(factor, np.sin(m * phi)).ravel())
    Y = np.stack(cols, 1)
    np.testing.assert_allclose((Y.T * area) @ Y, np.eye(25), atol=1e-12)
    for key, cases in saved("sampling")["cases"].items():
        if key.startswith("L3-"):
            stack = []
            for label in ("2-8", "9-24", "25-64", "65+"):
                c = np.array(cases[label]["parity"]["coeff"])
                groups = [slice(j * j, (j + 1) ** 2) for j in range(5)]
                stack.append(np.array([Y[:, g] @ c[g] for g in groups]))
            end = sum(cases["65+"]["parity"][k] for k in ("train", "test")) + 64
            yield key, area, np.array(stack), end


def test_harmonic_extensions():
    result = ball.run()
    files = saved("ball")
    r0 = saved("angular")["panels"]["L3"]["chart"]["r0"]
    u, w = roots_legendre(96)
    u, w = (1 + u) / 2, w / 2
    for key, omega, profiles, _ in skies():
        row = result["cases"][key]
        assert row["rise_min"] > 1 > row["fall_max"]
        for label, data in zip(("2-8", "9-24", "25-64", "65+"), profiles, strict=True):
            entry = row["profiles"][label]
            for field, value in entry.items():
                np.testing.assert_allclose(
                    value,
                    files["cases"][key]["profiles"][label][field],
                    atol=1e-9,
                    rtol=0,
                )
            wall = data.sum(0)
            assert entry["bounds"][0] <= wall.min() <= wall.max() <= entry["bounds"][1]
            assert entry["area"][0] <= omega @ (1 / wall) <= entry["area"][1]
            for name, power in [("smooth", 2), ("thin", 32)]:
                H = (u[:, None] ** np.arange(5)) @ data
                q = 1 + u[:, None] ** power * (H - 1)
                vol = (3 * w * u**2) @ ((1 / q) @ omega)
                assert entry[name][0] < vol < entry[name][1]
            # R'' from the cubic term of R = r/sqrt(q) on outgoing rays.
            centre = -12 * (1 - (wall @ omega)) / 2 / r0**2
            assert centre < 0
            np.testing.assert_allclose(entry["centre_Rkk"], centre, atol=1e-10)


def test_radial_convergence_and_volume():
    result = radar.run()
    L = result["L"]
    stored = saved("radar")
    assert result["ratio"] == 3
    assert np.isclose(L, stored["L"])
    # Composite quadrature concentrates nodes near the very narrow wall layer.
    x, w = roots_legendre(48)
    grid = np.array([0, 0.5, 0.95, 0.99, 0.999, 1])
    step = np.diff(grid)[:, None] / 2
    u = (grid[:-1, None] + step * (1 + x)).ravel()
    weights = (step * w).ravel()
    for key, omega, profiles, end in skies():
        props = result["cases"][key]
        for k, v in props.items():
            np.testing.assert_allclose(v, stored["cases"][key][k], rtol=1e-8, atol=1e-9)
        rates = np.array([props["slow"], props["fast"]])
        p = np.exp(rates[:, None] * (1 - 1 / u))
        F = 1 / (3 * np.sqrt(profiles.sum(1)))
        d = props["slack"]
        assert np.all((props["m"] <= F) & (F <= 1 - d))
        times = np.array([5.0, 16.5, 44.5, (65 + end) / 2])
        assert np.min(np.diff(times)) == result["spacing"]
        assert min(props["radial_bounds"]) > 1
        for sign in (1, -1):
            A = d / 4 + d / 12 * np.arange(4)
            if sign < 0:
                A = A[::-1]
            g = np.stack(
                [np.broadcast_to(A[:, None], F.shape), 1 - F - A[:, None]], axis=1
            )
            np.testing.assert_allclose(1 - g.sum(1), F)
            # Differentiate volume with respect to the interpolation parameter.
            # The derivative is affine, hence endpoint checks cover the interval.
            for i, dt in enumerate(np.diff(times)):
                delta = g[i + 1] - g[i]
                assert np.max(abs(delta[1])) <= props["change"]
                deriv = -(p.T @ delta)
                for endpoint in (i, i + 1):
                    v = u[:, None] - p.T @ g[endpoint]
                    assert np.all(v >= props["m"] * u[:, None])
                    rate = 6 * weights @ ((v * deriv) @ omega)
                    assert -sign * rate > props["margin"] > 0
                for z in [0.0, (3 - np.sqrt(3)) / 6, 0.5, (3 + np.sqrt(3)) / 6, 1.0]:
                    f = z**3 * (10 - 15 * z + 6 * z * z)
                    df = 30 * z * z * (1 - z) ** 2 / dt
                    ddf = 60 * z * (1 - z) * (1 - 2 * z) / dt**2
                    # Both signs of the radial null derivative. Divide each
                    # positive contribution by p_n / u^4 to avoid underflow.
                    for n, coeff, diff in zip(
                        rates, g[i] + f * delta, delta, strict=True
                    ):
                        for direction in (-1, 1):
                            for pos in (0.05, 0.7, 0.99, 1.0):
                                term = coeff * n * (n - 2 * pos) + diff * (
                                    L**2 * ddf * pos**4
                                    + direction * 2 * L * df * n * pos**2
                                )
                                assert np.min(term) > 1
