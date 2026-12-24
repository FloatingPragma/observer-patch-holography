"""Independent checks by quadrature and Ricci in four coordinates."""

from fractions import Fraction
import json

from flint import ctx
import numpy as np
import pytest
from scipy.special import roots_legendre, sph_harm_y

from .. import sky, test_radar
from . import bounds


def test_report_and_controls():
    report = bounds.run()
    stored = json.loads((bounds.HERE / "bounds.json").read_bytes())
    for field in ("powers", "null_coefficients", "volume_change_floor"):
        assert report[field] == stored[field]
    for branch in ("grow", "shrink"):
        np.testing.assert_allclose(
            report["radial_at_45"][branch],
            stored["radial_at_45"][branch],
            atol=1e-13,
            rtol=0,
        )
    assert report["cases"].keys() == stored["cases"].keys()
    assert len(report["cases"]) == 4
    for key, row in report["cases"].items():
        saved = stored["cases"][key]
        for field in ("sky", "relay"):
            for name, value in row[field].items():
                np.testing.assert_allclose(
                    value, saved[field][name], atol=1e-13, rtol=0
                )
        assert row["within_history"] == saved["within_history"] == (key != "L3-2804")
        assert row["relay"]["shrink_upper"] < 7 < row["relay"]["necessary_if_growing"]
    with pytest.raises(ValueError):
        bounds.certificate(a=8)
    with pytest.raises(ValueError):
        bounds.certificate(b=1000)
    with ctx.workprec(128):
        Y = bounds.grid()
        with pytest.raises(AssertionError):
            bounds.angular_bounds(Y, [0.3, 0.1] + [0] * 23)
        with pytest.raises(AssertionError):
            bounds.relay(49.232, 0.158)
        with pytest.raises(AssertionError):
            bounds.relay(49.232, 0.164)
        j = np.arange(0, Y.nrows(), 13)
        y = [[float(Y[int(i), k]) for k in range(25)] for i in j]
        other = sky.harmonics(j // 64 * np.pi / 32, j % 64 * np.pi / 32)
        np.testing.assert_allclose(y, other, atol=1e-13)


def test_volume_and_deadline():
    # Resolve the narrow correction by composite Legendre quadrature.
    report = bounds.run()
    cuts = np.array([0, 0.5, 0.95, 0.99, 0.999, 0.9999, 1])
    x, w = roots_legendre(40)
    h = np.diff(cuts)[:, None] / 2
    u = (cuts[:-1, None] + h * (x + 1)).ravel()
    p = np.exp(np.outer([13, 3072], 1 - 1 / u))
    for key, area, degrees, _ in test_radar.skies():
        rows = report["cases"][key]
        k = degrees.sum(axis=1)
        for profile, window in zip(k, bounds.CUTS, strict=True):
            lower, upper = rows["sky"][window]
            assert lower <= profile.min() <= profile.max() <= upper
        target = (1 / (9 * k)) @ area
        for direction in (1, -1):
            A = np.linspace(1 / 6, 5 / 24, 4)[::direction]
            W = u**2 - np.column_stack([A, 1 - target - A]) @ p
            vol = 3 * W @ (h * w).ravel()
            assert min(-direction * np.diff(vol)) > float(
                Fraction(report["volume_change_floor"])
            )
    # Independent excursion bound by chord errors on a radial mesh.
    L = test_radar.saved("radar")["L"]
    angle = test_radar.saved("relay")["L3-1804"]["chart"]["angle"]

    def separation(r, shrink):
        A = 5 / 24 if shrink else 1 / 6
        B = 0 if shrink else 1
        return np.sqrt(
            r**2
            - L**2 * (A * np.exp(13 * (1 - L / r)) + B * np.exp(3072 * (1 - L / r)))
        )

    # For the lower envelope use the endpoint farther from 45 on
    # either side. W'' <= 2, so allow a chord error of h²/4 instead
    # by sampling all smaller excursions on the same mesh.
    eps = np.linspace(0, 3.5, 5001)
    d = np.minimum(separation(45 - eps, False), separation(45 + eps, False))
    d2 = np.minimum.accumulate(d**2)[1:] - (eps[1] ** 2) / 4
    assert np.min(4 * eps[:-1] ** 2 + angle**2 * d2) > 49
    assert angle * separation(45, True) < 7
    # Direct centered second difference of the stationary optical radius.
    rr = report["radial_at_45"]
    assert rr["shrink"][0] - rr["grow"][1] > 0.00130
    for label in ("shrink", "grow"):
        h = 0.01
        left, center, right = separation(45 + h * np.arange(-1, 2), label == "shrink")
        curvature = -2 * (left - 2 * center + right) / center / h**2
        assert rr[label][0] < curvature < rr[label][1]


def ricci(W, first, second, theta):
    """Levi-Civita connection directly from the diagonal metric and its jets."""
    s = np.sin(theta)
    g = np.diag([-1.0, 1.0, W, W * s**2])
    inv = np.linalg.inv(g)
    dg = np.zeros((4, 4, 4))
    ddg = np.zeros((4, 4, 4, 4))
    dg[:, 2, 2] = first
    dg[:, 3, 3] = first * s**2
    dg[2, 3, 3] += W * np.sin(2 * theta)
    ddg[:, :, 2, 2] = second
    ddg[:, :, 3, 3] = second * s**2
    ddg[:, 2, 3, 3] += first * np.sin(2 * theta)
    ddg[2, :, 3, 3] += first * np.sin(2 * theta)
    ddg[2, 2, 3, 3] += W * 2 * np.cos(2 * theta)
    low = (dg.transpose(1, 0, 2) + dg.transpose(1, 2, 0) - dg) / 2
    dlow = (ddg.transpose(0, 2, 1, 3) + ddg.transpose(0, 2, 3, 1) - ddg) / 2
    con = np.einsum("ij,jkl->ikl", inv, low)
    deriv = np.einsum("ij,ajkl->aikl", inv, dlow)
    deriv -= np.einsum("ij,ajh,hkl->aikl", inv, dg, con)
    return (
        np.einsum("iijk->jk", deriv)
        - np.einsum("kiji->jk", deriv)
        + np.einsum("iih,hjk->jk", con, con)
        - np.einsum("ikh,hji->jk", con, con)
    )


def cut(coeff, theta, phi):
    """Wall area multiplier, angular gradient and coordinate Hessian."""
    ell, m = np.tril_indices(5)
    y, dy, ddy = sph_harm_y(ell, m, theta, phi, diff_n=2)
    t = np.array(coeff)
    idx = np.cumsum(1 + (m > 0).astype(int)) - 1
    c = np.where(m > 0, np.sqrt(2) * (t[idx - 1] - 1j * t[idx]), t[idx])
    c *= np.sqrt(4 * np.pi)
    k, d, h = (np.tensordot(c, b, axes=1).real for b in (y, dy, ddy))
    return 1 / (9 * k), -d / (9 * k**2), (2 * np.outer(d, d) / k - h) / (9 * k**2)


def check_point(pos, coef, rate, accel, grad, grad_rate, Hess, theta, axis):
    a = np.array([13, 3072])
    p = np.exp(a * (1 - 1 / pos))
    dp = a * p / pos**2
    ddp = a * (a - 2 * pos) * p / pos**4
    W = pos**2 - coef @ p
    first = np.array([-rate @ p, 2 * pos - coef @ dp, *(grad * p[1])])
    second = np.empty((4, 4))
    second[0] = np.array([-accel @ p, -rate @ dp, *(grad_rate * p[1])])
    second[1] = np.array([-rate @ dp, 2 - coef @ ddp, *(grad * dp[1])])
    second[2:, :2] = second[:2, 2:].T
    second[2:, 2:] = Hess * p[1]
    R = ricci(W, first, second, theta)
    # Compare the full Ricci calculation with the null decomposition.
    t, u = first[:2]
    tt, tu = second[0, :2]
    uu = second[1, 1]
    s = np.sin(theta)
    log_grad = first[2:] / (2 * W)
    log_hess = (second - np.outer(first, first) / W) / (2 * W)
    lap = log_hess[2, 2] + log_hess[3, 3] / s**2 + log_grad[0] / np.tan(theta)
    diagonal = np.array([-1.0, 1.0, W, W * s**2])
    einstein = R - 0.5 * np.diag(diagonal) * (np.diag(R) @ (1 / diagonal))
    energy = 1 - lap - uu + (t**2 + u**2) / (4 * W)
    np.testing.assert_allclose(einstein[0, 0] * W, energy, atol=1e-10, rtol=1e-10)
    flux = np.linalg.norm(einstein[0, 1:] / np.sqrt(diagonal[1:]))
    assert einstein[0, 0] > flux
    c, x, y = axis.T
    d = np.column_stack([np.ones_like(c), c, x / np.sqrt(W), y / (s * np.sqrt(W))])
    computed = W * np.sum(d * (d @ R), axis=1)
    mixed = log_hess[:2, 2:] @ np.stack([x, y / s])
    direct = (
        c**2 * (-tt - uu + (t**2 + u**2) / (2 * W))
        + c * (-2 * tu + t * u / W)
        + (1 - c**2) * (1 - lap - (tt + uu) / 2 + t**2 / (2 * W))
        - 2 * np.sqrt(W) * (mixed[0] + c * mixed[1])
    )
    np.testing.assert_allclose(computed, direct, rtol=1e-9, atol=1e-10)
    assert min(computed) >= np.array([263 / 192, 1059015 / 4]) @ p / pos**4


def test_all_components():
    np.testing.assert_allclose(
        ricci(1, np.array([0, 2, 0, 0]), np.diag([0, 2, 0, 0]), 0.35), 0, atol=1e-13
    )
    L = test_radar.saved("radar")["L"]
    axis = np.array(np.meshgrid(*[[-1, 0, 1]] * 3)).reshape(3, -1).T
    axis = axis[np.any(axis, 1)]
    axis = axis / np.linalg.norm(axis, axis=1)[:, None]
    for key, history in test_radar.saved("sampling")["cases"].items():
        if not key.startswith("L3"):
            continue
        end = 64 + sum(history["65+"]["parity"][i] for i in ("train", "test"))
        gaps = np.diff([5, 16.5, 44.5, (65 + end) / 2]) / L
        for theta, phi in [(0.32, 2.3), (1.71, -0.9)]:
            jets = [cut(history[w]["parity"]["coeff"], theta, phi) for w in bounds.CUTS]
            for sign in (-1, 1):
                A = np.linspace(1 / 6, 5 / 24, 4)[::sign]
                for i, length in enumerate(gaps):
                    q, grad, h = jets[i]
                    dq, dg, dh = [
                        right - left
                        for right, left in zip(jets[i + 1], jets[i], strict=True)
                    ]
                    for j in (0, 0.2, 0.5, 0.8, 1):
                        f = j**3 * (10 - 15 * j + 6 * j**2)
                        df = 30 * j**2 * (1 - j) ** 2 / length
                        ddf = 60 * j * (1 - j) * (1 - 2 * j) / length**2
                        delta = np.array([sign / 72, -dq - sign / 72])
                        coeff = np.array([A[i], 1 - q - A[i]]) + f * delta
                        for pos in (0.65, 0.94, 0.999, 1):
                            check_point(
                                pos,
                                coeff,
                                df * delta,
                                ddf * delta,
                                grad + f * dg,
                                df * dg,
                                h + f * dh,
                                theta,
                                axis,
                            )
