"""Independent integral on the regular infinite chart and an independent peak search."""

import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq

ROOTS = np.array([brentq(lambda y: y + j * np.expm1(-y), 2, 6) for j in (3, 5)])

pi = np.pi
N = 768


def lattice(order):
    # Integrate the elementary arcsine density without elliptic special functions.
    t, v = roots_legendre(320)
    t = (t + 1) * pi / 4
    v = v / (8 * pi)
    y, z = roots_legendre(order)
    saddle = np.arccos(5 / 9)
    # No upper alias from the third-sample ladder after the saddle and endpoint zeros.
    p = np.r_[(1 + y) * saddle / 2, saddle + (1 + y) * (pi / 3 - saddle) / 2]
    w = np.r_[z * saddle / 2, z * (pi / 3 - saddle) / 2]
    m = 18 * (1 - np.cos(p))
    b = (5 - m / 2 + np.sqrt(9 - m)) / 2
    a = (8 - m) ** 2 / (16 * b)
    c = np.minimum(b, 1)
    d = np.maximum(b, 1)
    r = a[:, None] * np.cos(t) ** 2 + c[:, None] * np.sin(t) ** 2
    dr = (d - c)[:, None] + (c - a)[:, None] * np.cos(t) ** 2
    dos = (1 / np.sqrt(r * dr)) @ v
    k = np.cos(3 * p)
    q = 4 * (5 / 9) ** 3 - 3 * (5 / 9)
    gain = (((1 + k) / 2) * (k - q) / (1 - q)) ** 2
    # Common positive gain cancels.
    sums = []
    for j in range(0, N + 1, 32):
        ix = np.arange(j, min(j + 32, N + 1))
        sums.extend(np.exp(-3j * np.outer(ix, p)) @ (gain * dos * w))
    return np.asarray(sums) ** 2


def get_rates(r):
    h = N + 0.5
    j = np.arange(1, N // 2 + 1)
    t, v = roots_legendre(48)
    t = (1 + t) / 2
    v /= 2
    # In the last sample cell use 1-s = t^8/h, which integrates the
    # logarithmic interval coordinate without a finite cutoff.
    lag = np.arange(N // 2 + 1, N + 1)
    c = N - lag[:, None] + t**8
    outer = np.log((2 * h - c) / c) / (2 * pi)
    a = np.r_[np.log((h + j) / (h - j)) / (2 * pi), outer.ravel()]
    b = np.r_[r[j], (r[lag, None] * 8 * t**7 * v).ravel()]
    step = a[0]

    def density(x):
        return float(0.5 * r[0].real + (b @ np.exp(-1j * x * a)).real)

    beta = np.log(density(-1) / density(1))
    peaks = []
    for z in (0, 2):

        def slope(x):
            w = b * np.exp(-1j * x * a)
            return w.imag @ a + (0.5 * r[0].real + w.real.sum()) * (
                step / np.tan(0.5 * x * step) + z / x
            )

        x = brentq(slope, 1.0, 7.0, xtol=1e-11)
        peaks.append(float(x * beta))
    return dict(
        beta=float(beta),
        peaks=peaks,
        ppm=((np.array(peaks) / ROOTS - 1) * 1e6).tolist(),
    )


if __name__ == "__main__":
    expected = np.array([2.82143033, 4.96515282])
    for order in (1664, 2560):
        ans = get_rates(lattice(order))
        np.testing.assert_allclose(ans["peaks"], expected, rtol=0, atol=5e-9)
        print(order, ans)
