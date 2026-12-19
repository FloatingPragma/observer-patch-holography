"""Verify common work and terminal errors from full-trajectory least squares."""

import numpy as np
from scipy.linalg import solve_banded
from scipy.stats import ncx2

from . import joint
from .test_end import N, PIN, ROOT, batch, load, records

PRICES = ("first", "mid")


def audit(info, tape):
    modes, s, B, f, gradient, coeff, x, v = batch(info, tape, details=True)
    T = len(f)
    absolute = (
        np.vstack(((tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1])) @ modes
    )
    z = tape["rate"] @ np.array([0, 0.4, 0, -0.6])
    delta = (f - z @ B.T) @ modes
    g = f @ modes
    lag = np.vstack((g[1:], np.zeros_like(g[:1])))
    # In each mode the full design is H = [I; A] with A the difference
    # from zero, and independent errors of variance 3 and R respectively.
    # Solve (H' C^-1 H) L = w for both price functionals together.
    W = np.stack([lag / 6, (g + lag) / 12], axis=2)
    R = 39 / 25 * s**2
    L = np.empty_like(W)
    for j, r in enumerate(R):
        band = np.full((3, T), -1 / r)
        band[1] = 1 / 3 + 2 / r
        band[1, -1] = 1 / 3 + 1 / r
        L[:, j] = solve_banded((1, 1), band, W[:, j])
    AL = np.diff(L, axis=0, prepend=np.zeros_like(L[:1]))
    # Any linear unbiased terminal estimate a has H' a = e_T, so its
    # covariance with the optimal work estimate is exactly L_T.
    opening = np.einsum("tmp,mt->mp", L[-N:], coeff[:, :N])
    loops = np.einsum("tmp,mt->mp", AL[1 - N :], coeff[:, N:])
    np.testing.assert_allclose(opening + loops, L[-1], atol=1e-12)
    terminal, variance, cov = joint.arm(info, tape)
    a = np.column_stack([terminal, *[cov[k] for k in PRICES]])
    b = np.column_stack([x, L[-1]])
    np.testing.assert_allclose(a.T @ a, b.T @ b, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(variance, v)
    P = L / 3
    Q = AL / R[None, :, None]
    work = (
        gradient
        + np.einsum("tmp,tm->p", P, absolute)
        + np.einsum("tmp,tm->p", Q, delta)
    )
    work[0] += np.sum(g * g) / 12
    var = np.einsum("tmp,tmp->p", L, W)
    # Use original corner coordinates since the first report errors are shared.
    common = -np.sqrt(39 / 25) * B.T @ modes @ Q[0]
    return dict(
        x=x,
        v=v,
        cov=L[-1],
        mean=work,
        var=var,
        common=common,
        moves=np.count_nonzero(f),
    )


def test_joint():
    report = load("joint.json")
    assert report["manifest"] == PIN == records.booking.digest(ROOT / "manifest.json")
    assert report["plan"] == records.booking.digest(ROOT.parent / "JOINT.md")
    assert report["tail"] == 0.0025
    pairs = {}
    for key, i, t in records.cases(ROOT):
        _, name, arm = key.split("/")
        pairs.setdefault(name, {})[arm] = audit(i, t)
    assert len(pairs) == 16
    x, S, c = [], [], []
    means, variances = [], []
    for pair in pairs.values():
        a, b = pair["a"], pair["b"]
        if a["moves"] < b["moves"]:
            a, b = b, a
        means.append(a["mean"] - b["mean"])
        variances.append(
            a["var"] + b["var"] - 2 * np.sum(a["common"] * b["common"], axis=0)
        )
        for sign, row in ((1, a), (-1, b)):
            x.extend(row["x"])
            S.extend([sign] * len(row["x"]))
            c.extend(sign * row["cov"] / row["v"] / len(pairs))
    mean = np.mean(means, axis=0)
    variance = np.sum(variances, axis=0) / len(pairs) ** 2
    v = a["v"]
    x, S, c = map(np.asarray, (x, S, c))
    assert len(x) == report["modes"] == 1312 and S.sum() == 0
    scale = 1 / (12 * len(pairs))
    for j, key in enumerate(PRICES):
        result = report["prices"][key]
        # Complete the square in the independent standard normal coordinates.
        shifted = x - S * c[:, j] / (2 * scale)
        score = shifted @ shifted / v
        np.testing.assert_allclose(score, result["score"])
        np.testing.assert_allclose(
            ncx2.cdf(score, len(x), result["upper"]), report["tail"]
        )
        residual = mean[j] - scale * (S @ x**2)
        projected = v * (c[:, j] @ c[:, j])
        independent = variance[j] - projected
        linear = result["upper"] * (2 * scale * v) ** 2
        quadratic = 2 * len(x) * (scale * v) ** 2
        tau = -np.log(report["tail"])
        error = (
            np.sqrt(2 * tau * (independent + linear + quadratic)) + 2 * scale * v * tau
        )
        expected = [
            residual,
            projected,
            independent,
            linear,
            quadratic,
            error,
            residual - error,
        ]
        fields = [
            "residual",
            "projected_work_variance",
            "independent",
            "linear",
            "quadratic",
            "error",
            "lower",
        ]
        np.testing.assert_allclose(
            expected, [result[k] for k in fields], rtol=1e-10, atol=1e-10
        )
        assert independent > 0 and residual > error
