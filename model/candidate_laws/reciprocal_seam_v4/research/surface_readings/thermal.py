"""Finite spectra and joint comparison for a two-width interval thermometer."""

import json
from pathlib import Path
import numpy as np
from numpy import pi
from scipy.interpolate import CubicSpline, make_interp_spline
from scipy.linalg import eigh_tridiagonal
from scipy.signal import fftconvolve
from scipy.optimize import brentq
from scipy.special import roots_jacobi
from scipy.fft import dct

HERE = Path(__file__).resolve().parent
ROOTS = np.array([brentq(lambda y: y + j * np.expm1(-y), 2, 6) for j in (3, 5)])
target = ROOTS
eta = np.cos(3 * np.arccos(5 / 9))
FILTER = np.convolve([0.25, 0.5, 0.25], np.array([0.5, -eta, 0.5]) / (1 - eta))
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"


def measurement(x, end=244, uniform=False, allwindows=True):
    m = np.arange(end + 1)
    s = m / end
    weights = np.stack(
        [
            np.sin(pi * s) ** 2,
            (s * (1 - s)) ** 4,
            (s * (1 - s)) ** 6,
            s**2 * (1 - s) ** 4,
            s**2 * (1 - s) ** 6,
            s * (1 - s) ** 4,
            s * (1 - s) ** 3,
        ]
    )
    if not allwindows:
        weights = weights[-1:]
    weights /= weights.sum(axis=1)[:, None]
    A = np.zeros((len(weights), len(x), end + 1), complex)
    for M in range(1, end):
        h = M + 0.5
        y = m[: M + 1] / h
        r = (y if uniform else np.arctanh(y)) / pi
        u = (1 - y * y) ** (0 if uniform else 0.5)
        A[:, :, : M + 1] += (
            weights[:, M, None, None]
            * pi
            * h
            * h
            * u[None, None, :]
            * np.exp(-1j * x[:, None] * r)
        )
    A[:, :, 0] *= 0.5
    return A / (pi**2 + x[None, :, None] ** 2)


def reader(x, uniform=False, allwindows=True):
    a = measurement(x, 244, uniform, allwindows)
    b = measurement(x, 122, uniform, allwindows)
    c = a.real.sum(axis=2)
    d = b.real.sum(axis=2)
    y = (np.pad(b, ((0, 0), (0, 0), (0, 122))) * c[:, :, None] - a * d[:, :, None]) / (
        c - d
    )[:, :, None]
    return (
        y,
        a[-1],
        dict(
            dc_residual=float(np.max(abs(y.real.sum(axis=2)))),
            ratio_at_zero=float(d[-1, len(x) // 2] / c[-1, len(x) // 2]),
            max_long_weight=float(np.max(abs(d[-1] / (c[-1] - d[-1])))),
        ),
    )


def dct_projection(mu):
    n = len(mu)
    psi = (np.arange(n) + 0.5) * pi / n
    weights = (2 * (mu @ np.cos(np.outer(np.arange(n), psi))) - mu[0]) / n
    return np.arccos((2 + np.cos(psi)) / 3), weights


def rules(a, b):
    def spec(diag, off):
        val, v = eigh_tridiagonal(diag, off, lapack_driver="stev")
        return val, v[0] ** 2, v[-1] ** 2

    g, w, tail = spec(a, b[:-1])
    assert 0.5 < min(g) <= max(g) < 1
    low = sum(tail / (0.5 - g))
    high = sum(tail / (1 - g))
    b2 = 0.5 / (high - low)
    d = 1 - b2 * high
    lob, u, _ = spec(np.r_[a, d], np.r_[b[:-1], np.sqrt(b2)])
    assert abs(lob[0] - 0.5) < 1e-13 and abs(lob[-1] - 1) < 1e-13
    lob[0], lob[-1] = 0.5, 1.0
    return ((g, w), (lob, u))


def covariance(x):
    t = np.arccos(x)
    a = np.arange(245)[:, None] * t
    # Three-spaced five-tap amplitude evaluated as a polynomial in y=cos(theta).
    c = 4 * x**3 - 3 * x
    q = 4 * (5 / 9) ** 3 - 3 * (5 / 9)
    gain = 0.25 * ((1 + c) * (c - q) / (1 - q)) ** 2
    return ((np.cos(a) - 1) - 1j * np.sin(a)) * gain * 2 * np.sin(t) / (1 + x)


def propagate(high, low, op, x, pad=2e-12):
    middle = 0.5 * (high + low)
    # Sensitivity allowance on the recomputed lag comparisons, including the imaginary part.
    r = 0.5 * abs(high.real - low.real) + pad
    e = (op @ middle).real
    D = op.real * r[None, :]
    lag = np.abs(D).sum(1)
    numerical = pad * abs(op.imag).sum(1)
    step = x[1] - x[0]
    N = len(e)
    reference = step * np.convolve(e, e, mode="same")
    linear = 2 * step * fftconvolve(D, e[:, None], axes=0, mode="same")
    linear_check = 2 * step * np.convolve(e, D[:, 119], mode="same")
    assert max(abs(linear_check - linear[:, 119])) < 1e-11
    remainder = step * np.convolve(
        lag + numerical, lag + numerical, mode="same"
    ) + 2 * step * np.convolve(abs(e), numerical, mode="same")
    assert np.all(remainder >= 0)
    rad = abs(linear).sum(1) + remainder
    pos = (x >= 0) & (x <= 8)
    m, n = [int(np.argmin(abs(x - q))) for q in [-1, 1]]
    beta = [
        float(np.log((reference[m] - rad[m]) / (reference[n] + rad[n]))),
        float(np.log((reference[m] + rad[m]) / (reference[n] - rad[n]))),
    ]
    assert np.min(reference[pos] - rad[pos]) > 0
    result = dict(
        beta=beta,
        floor=float(min(reference[pos] - rad[pos])),
        max_err=float(max(rad[pos])),
        max_remainder=float(max(remainder[pos])),
    )
    # The interpolation weights apply to the linear term and the independent remainder alike.
    grid = x[pos]
    F = CubicSpline(x, np.eye(N), axis=0)
    b0 = F(grid)
    b1 = F(grid, 1)
    b2 = F(grid, 2)
    for q in (2, 4):
        G = q * b0 + grid[:, None] * b1
        gp = (q + 1) * b1 + grid[:, None] * b2
        bern = np.stack(
            [G[:-1], G[:-1] + step * gp[:-1] / 3, G[1:] - step * gp[1:] / 3, G[1:]],
            axis=1,
        )
        mat = bern.reshape(-1, N)
        c = (mat @ reference).reshape(-1, 4)
        w = (np.abs(mat @ linear).sum(1) + abs(mat) @ remainder).reshape(-1, 4)
        before = np.where(np.min(c - w, axis=1) <= 0)[0]
        after = np.where(np.max(c + w, axis=1) >= 0)[0]
        assert len(before) and len(after)
        il = before[0]
        ih = after[-1] + 1
        assert 0 < il <= ih < len(grid) - 1

        # Subdivide just the undecided spline segments. Each carries one cubic.
        def split(t):
            i = (t[:, 1:] + t[:, :-1]) / 2
            j = (i[:, 1:] + i[:, :-1]) / 2
            k = j.mean(1)
            return np.stack(
                [t[:, 0], i[:, 0], j[:, 0], k, k, j[:, 1], i[:, 2], t[:, 3]], axis=1
            ).reshape(-1, 4)

        ctl_lo = c[il:ih] - w[il:ih]
        ctl_hi = c[il:ih] + w[il:ih]
        for _ in range(10):
            ctl_lo = split(ctl_lo)
            ctl_hi = split(ctl_hi)
        left = float(grid[il] + np.where(ctl_lo.min(1) <= 0)[0][0] * step / 1024)
        right = float(
            grid[il] + (np.where(ctl_hi.max(1) >= 0)[0][-1] + 1) * step / 1024
        )
        interval = [left * beta[0], right * beta[1]]
        result[str(q)] = dict(
            raw=[left, right],
            scaled=interval,
            segments=int(ih - il),
            target=float(target[q // 2 - 1]),
        )
    result["ratio"] = [
        result["2"]["raw"][0] / result["4"]["raw"][1],
        result["2"]["raw"][1] / result["4"]["raw"][0],
    ]
    return result


def verify(group, z, op, x):
    y = np.array(group).mean(axis=0)
    e = (op @ y.mean(axis=0)).real
    D = np.hstack(
        (op.real * (abs(y[0] - y[1]).real / 2 + 2.01e-12), op.imag * 2.01e-12)
    )
    # In the imaginary direction and in the real direction additional
    # numerical allowances are distinct. Use the same full row of errors.
    linear = np.stack([0.1 * np.convolve(e, u, mode="same") for u in D.T], axis=1)
    r = 0.05 * np.convolve(e, e, mode="same")
    F = make_interp_spline(x, np.eye(len(x)))
    # One third and two thirds determine the two interior Bernstein coefficients.
    basis = np.array([[1.0, 0, 0, 0], [8, 12, 6, 1], [1, 6, 12, 8], [0, 0, 0, 1]])
    basis[1:3] /= 27

    def bern(a, b):
        y = np.linspace(a, b, 4)
        v = np.stack(
            [
                q * F(y * t) + t * y[:, None] * F(y * t, 1)
                for q, t in zip([2, 4], ROOTS)
            ],
            axis=1,
        )
        return (np.linalg.inv(basis) @ v.reshape(4, -1)).reshape(4, 2, len(x))

    radii = {}

    # Direct convolution quadratic form at the active cells.
    def quad(t):
        from scipy.linalg import hankel

        h = np.r_[np.zeros(400), t, np.zeros(400)]
        mat = hankel(h[:801], h[800:])
        return 0.05 * abs((D.T @ mat) @ D).sum()

    for j, p in enumerate(ROOTS):
        start = int(np.floor(z["knots"][0] * p * 20))
        stop = int(np.floor(z["knots"][-1] * p * 20))
        for k in range(start, stop + 1):
            radii[j, k] = max(
                quad(v) for v in bern(k / (20 * p), (k + 1) / (20 * p))[:, j]
            )
    margins = []
    s = abs(D).sum(1)
    q = 0.05 * np.convolve(s, s, mode="same")
    ub = r[420] + abs(linear[420]).sum() + q[420]
    for a, b, coeff in zip(z["knots"], z["knots"][1:], z["multipliers"]):
        cells = [int((a + b) * 10 * p) for p in ROOTS]
        assert all(
            k / 20 - 1e-12 <= a * p <= b * p <= (k + 1) / 20 + 1e-12
            for k, p in zip(cells, ROOTS)
        )
        point = bern(a, b)
        weights = np.asarray(coeff)
        em = 0.5 * (np.exp(1 / a) + np.exp(1 / b))
        coeffs = (
            point[:, 0] * weights[1]
            + point[:, 1] * weights[2]
            + (F(-1) - em * F(1)) * weights[0]
        )
        centre = coeffs @ r
        rest = abs(coeffs @ linear).sum(1)
        price = abs(weights[0]) * (q[380] + em * q[420] + (np.exp(1 / a) - em) * ub)
        radius = sum(abs(weights[j + 1]) * radii[j, k] for j, k in enumerate(cells))
        mark = max(min(centre - rest), min(-centre - rest)) - price - radius
        margins.append(float(mark))
    return dict(
        count=len(margins),
        excluded=int(np.sum(np.array(margins) > 1.0e-11)),
        smallest=min(margins),
    )


def values(z):
    theta = np.arccos((2 + z) / 3)
    n = np.arange(245)
    k = 3 * np.arange(-2, 3)
    f = np.cos(np.outer(theta, k)) @ FILTER
    d = -(np.sin(np.outer(theta, k)) @ (k * FILTER))
    t = 2 * np.tan(theta / 2)
    v = t * f**2
    w = (1 + 0.25 * t**2) * f**2 + 2 * t * f * d
    osc = np.exp(-1j * np.outer(theta, n))
    deriv = (osc - 1) * w[:, None] - 1j * n[None, :] * osc * v[:, None]
    return (osc - 1) * v[:, None], deriv


def envelope(mom, lob, kind):
    extra = 1 if lob else 0
    x = roots_jacobi(129 - extra, kind + extra, kind + extra)[0]
    z = np.r_[-1.0, x, 1.0] if lob else x
    u = np.arange(258)
    point = np.cos(np.outer(np.arccos(z), u))
    slope = np.sin(np.outer(np.arccos(x), u)) * u / 258
    y, _ = values(z)
    _, dy = values(x)
    scale = -np.sqrt(1 - x * x) / (258 * 3 * np.sin(np.arccos((2 + x) / 3)))
    A = np.vstack([point, slope])
    B = np.vstack([y.real, dy.real * scale[:, None]])
    coef = np.linalg.solve(A, B)
    residual = np.max(abs(A @ coef - B))
    norm = np.max(np.sum(abs(coef), axis=0))
    return mom @ coef, dict(
        condition=float(np.linalg.cond(A)), norm=float(norm), residual=float(residual)
    )


def imaginary(mom):
    x = np.cos((np.arange(320) + 0.5) * np.pi / 320)
    h, _ = values(x)
    z = dct(h.imag, axis=0) / 320
    z[0] *= 0.5
    assert np.max(abs(z[258:])) < 1e-12
    return mom @ z[:258], float(max(abs(z[:258]).sum(0)))


def load(name):
    return json.loads((HERE / name).read_bytes())


def spectra(grid, leg):
    z = np.convolve(leg, leg, mode="same") * 0.05
    f = CubicSpline(grid, z)
    if min(f(-1), f(1)) <= 0:
        return None
    beta = np.log(f(-1) / f(1))
    ans = []
    # q R + x R' is cubic on each segment. Include both endpoints.
    for q in [2, 4]:
        u = f.c
        a = grid[:-1]
        coeff = np.array(
            [
                (q + 3) * u[0],
                (q + 2) * u[1] + 3 * a * u[0],
                (q + 1) * u[2] + 2 * a * u[1],
                q * u[3] + a * u[2],
            ]
        )
        roots = [0.0, 8.0]
        for j in range(400, 560):
            for r in np.roots(coeff[:, j]):
                if abs(r.imag) < 1e-10 and 0 <= r.real <= 0.05:
                    roots.append(grid[j] + r.real)
        ans.append(float(beta * max(roots, key=lambda x: x**q * f(x))))
    return ans


def reconstruct(rec, mu, level):
    lags = []
    for a, b, row in zip(rec["alpha"], rec["beta"], mu, strict=True):
        pair = []
        for nodes, weights in rules(np.array(a), np.array(b)):
            coords = 3 * nodes - 2 if level == 202 else nodes
            check = np.cos(np.outer(np.arange(len(row)), np.arccos(coords))) @ weights
            np.testing.assert_allclose(check, row, rtol=0, atol=3e-10)
            pair.append(covariance(nodes) @ weights)
        assert np.max(abs(pair[0].imag - pair[1].imag)) < 1e-10
        assert np.min(pair[0].real - pair[1].real) > -1e-11
        lags.append(pair)
    return np.array(lags)


def main():
    x = np.arange(-400, 401) * 0.05
    op = reader(x, False, False)[0][-1]
    linear = reader(x, True, False)[0][-1]
    saved = load("moments.json")
    src = load("jacobi202.json")
    cert = load("multipliers.json")
    assert saved["manifest"] == src["manifest"] == cert["manifest"] == PIN
    assert saved["faces"] == src["faces"]
    mu = np.array(saved["cheb"])
    bank = reconstruct(src, mu, 202)
    signed = []
    for row in mu:
        angles, weight = dct_projection(row)
        trace = covariance(np.cos(angles)) @ weight
        signed.append(spectra(x, (op @ trace).real))
        assert spectra(x, (linear @ trace).real) is None
    delta = np.array(signed[3:]) / ROOTS - 1
    print(
        "Relative RMS and largest individual errors",
        np.sqrt(np.mean(delta**2, axis=0)),
        np.max(abs(delta), axis=0),
    )
    assert np.allclose(
        np.sqrt(np.mean(delta**2, axis=0)), [0.0129, 0.0233], rtol=0, atol=0.00005
    )

    # Compare an independent interpolation using only the moment rows.
    hi = np.minimum.reduce([envelope(mu, False, j)[0] for j in (-0.5, 0, 0.5)])
    lo = np.maximum.reduce([envelope(mu, True, j)[0] for j in (-0.5, 0, 0.5)])
    imag = imaginary(mu)[0]
    ref = ROOTS[0] / ROOTS[1]
    for i, (a, b) in enumerate(bank):
        bounds = propagate(a, b, op, x)
        alternative = propagate(hi[i] + 1j * imag[i], lo[i] + 1j * imag[i], op, x)
        if saved["distances"][i] in (6, 16, 24):
            for r in [bounds, alternative]:
                assert not r["ratio"][0] <= ref <= r["ratio"][1]
        print("Aperture", i, bounds["ratio"], alternative["ratio"])

    def summary(label, group):
        high, low = group.mean(axis=0)
        bounds = propagate(high, low, op, x)
        peaks = spectra(x, (op @ ((high + low) / 2)).real)
        print(label, peaks, bounds["2"]["scaled"], bounds["4"]["scaled"])
        if label in cert["pools"]:
            cells = cert["pools"][label]
            left, right = cells["knots"][0], cells["knots"][-1]
            assert (
                left <= 1 / bounds["beta"][1] + 1e-11
                and right >= 1 / bounds["beta"][0] - 1e-11
            )
            assert np.min(np.diff(cells["knots"])) > 0
            v = verify(group, cells, op, x)
            assert v["excluded"] == len(cells["knots"]) - 1
            print(label, v)
        return peaks

    bank = bank / np.array(saved["areas"])[:, None, None]
    summary("central", bank[:3])
    other = summary("other", bank[3:])
    np.testing.assert_allclose(other, [2.822137, 4.964025], rtol=0, atol=2e-6)
    summary("all", bank)
    sphere = load("level8.json")
    basis = load("jacobi8.json")
    assert sphere["manifest_sha256"] == basis["manifest_sha256"]
    tape = np.vstack([sphere["faces_return"], sphere["electric"]])
    data = reconstruct(basis, tape / tape[:, :1], 8)
    summary("four probes", data[:4])
    summary("release", data[4:])


if __name__ == "__main__":
    main()
