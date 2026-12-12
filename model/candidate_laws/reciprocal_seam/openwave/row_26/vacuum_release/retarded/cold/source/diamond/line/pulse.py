"""Magnetic line. Compare signed c2 work and the entropy of the c5 interval."""

import argparse
import json
from math import comb, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import logsumexp, roots_legendre

HERE = Path(__file__).resolve().parent
C = 1 / sqrt(6)
ALPHA = sqrt(3) / (8 * pi)
KAPPA = 18
AXES = [(1, 0), (0, 1), (1, -1)]


def exact(m):
    """Midpoint work and second moment in scaled time-squared units."""
    beta = pi * comb(2 * m, m) / 4**m
    energy = pi * (sqrt(3) / 12) * (2 * m - 1) / (2 * C**2 * beta**2 * (2 * m - 2))
    return energy, energy / m


def lap(z):
    return 6 * z - sum(
        np.roll(z, (s * i, s * j), (0, 1)) for i, j in AXES for s in [-1, 1]
    )


def weights(m, n):
    """Midpoint loop coefficients from the even time pulse. Guard against wrap."""
    e = np.zeros((2 * n + 6,) * 2)
    e[:2, 0] = 0.5
    f = sqrt(n) * np.maximum(1 - (np.arange(n + 2) / n) ** 2, 0) ** m
    x, y = e, e - lap(e) / 18
    w = f[0] * e
    for a in f[1:n]:
        w += 2 * a * y
        x, y = y, 2 * y - lap(y) / 9 - x
    return w, f


def chart(m, n):
    w, f = weights(m, n)
    # Work from the electric differences. One reading per seam.
    xy = np.rint(np.fft.fftfreq(len(w)) * len(w))
    work = moment = 0.0
    for i, j in AXES:
        x, y = xy[:, None] - (1 + i) / 2, xy[None, :] - j / 2
        local = (w - np.roll(w, (i, j), (0, 1))) ** 2 * n / 108
        work += local.sum()
        moment += (local * (x * x + x * y + y * y)).sum() / (n * C) ** 2
    # Positive kick minus the opposite kick, divided by two.
    # A seam circulation is C times the stream z, so c2 only needs z and Phi.
    z, phi = w.copy(), np.zeros_like(w)
    report = []
    for _ in range(n):
        phi -= lap(z) / 3
        z += phi / 3
        report.append(phi[:2, 0].mean() / KAPPA)
    t = np.arange(1, n + 1) / n
    derivative = (f[2:] - f[:-2]) * n / 2
    signed = np.array(report) @ derivative
    shape = np.array(report) @ (t * t * derivative - t * f[1:-1])
    return dict(work=work, magnetic=signed, spatial_moment=moment, line_moment=shape)


def bins(m, length, cap=128, step=256, order=144, densities=(4, 32), shift=0):
    """Thermal occupations and displacement power, before substituting KMS slopes."""
    t, wt = roots_legendre(order)
    assert length > 1 + abs(shift)
    v = wt * (1 - t * t) ** m
    t = t + shift
    xi = (length**2 - t**2) / (2 * length)
    s = 2 * np.arctanh(t / length)
    v = v / xi**1.5
    nu = (np.arange(cap * step) + 0.5) / step

    def mode(r):
        phase = r[:, None] * s
        z = np.cos(phase) @ v
        if shift:
            z = z + 1j * (np.sin(phase) @ v)
        return abs(z) ** 2

    squared = np.concatenate([mode(r) for r in np.array_split(nu, cap)])
    x = 2 * pi * nu
    power = ALPHA * (nu**2 + 0.25) * np.tanh(x / 2) * squared / step
    log_n = -x - np.log(-np.expm1(-x))
    slopes = {}
    for density in densities:
        assert step % density == 0
        shape = (-1, step // density)
        a = power.reshape(shape).sum(axis=1)
        # n_B is exponentially small at the upper end. Preserve log occupations.
        log_mean = logsumexp(
            log_n.reshape(shape), b=power.reshape(shape), axis=1
        ) - np.log(a)
        slopes[str(density)] = a @ np.logaddexp(0, -log_mean)
    return dict(slopes=slopes, refined=power @ x)


def data():
    out = {}
    for m in [3, 4]:
        energy, moment = exact(m)
        results = {str(length): bins(m, length) for length in [3, 4, 5]}
        a = results["3"]["refined"]
        b = results["5"]["refined"]
        out[str(m)] = dict(
            energy=energy,
            moment=moment,
            steps={str(n): chart(m, n) for n in [16, 36, 64, 100]},
            intervals=results,
            shifted_quarter=bins(m, 4, shift=0.25),
            paired=(5 * b - 3 * a) / (16 * C),
            target=pi * energy / C,
        )
    return out


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k, v in x.items():
            verify(v, y[k])
    else:
        np.testing.assert_allclose(x, y, atol=1e-11, rtol=1e-10)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = data()
    if args.verify:
        verify(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified magnetic work and line entropy slopes.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
