"""Continuum Minkowski vacuum on separated ball cuts with a simultaneous pointer."""

from math import gamma, pi

import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre, spherical_jn, zeta

from ...unison_loom import relativity as kg
from . import records


def integrate(f):
    return quad(f, 0.0, 1.0, epsabs=1.0e-13)[0]


def profile(cal, index):
    ell, q, _, _, norm, *_ = cal[2][:, index]
    d = int(ell)

    def shape(r):
        return r**d * (1 - r * r) ** 2

    c = 1 / integrate(
        lambda r: r * r * shape(r) * spherical_jn(d, q * r) / np.sqrt(norm)
    )

    def f(r):
        return c * shape(r)

    length = integrate(lambda r: r * r * f(r) ** 2)
    gradient = integrate(
        lambda r: (d * f(r) - 4 * c * r ** (d + 2) * (1 - r * r)) ** 2
        + d * (d + 1) * f(r) ** 2
    )
    volume = integrate(lambda r: r**4 * f(r) ** 2 / (1 - r * r))
    velocity = integrate(lambda r: r * r * f(r) ** 2 / (1 - r * r))
    return dict(
        d=d, c=c, norm2=length, gradient=gradient, volume=volume, velocity=velocity
    )


def same(p):
    """Vacuum covariances per unit action using the radial Fourier integrals."""
    nu = p["d"] + 3.5

    def moment(exponent):
        b = (1 + exponent) / 2
        return (
            32
            * p["c"] ** 2
            * gamma(exponent)
            * gamma(nu + 1 - b)
            / (2**exponent * gamma(b) ** 2 * gamma(nu + b))
        )

    return np.diag([moment(6), moment(4)])


def lags(p, v, n, order=18):
    # Real Wightman function and its two time derivatives for timelike pairs.
    x, w = np.polynomial.legendre.leggauss(order)
    r = (x + 1) / 2
    a = p["c"] * r ** (p["d"] + 2) * (1 - r * r) ** 2 * w / 2
    separation = (
        r[:, None, None] ** 2
        + r[None, :, None] ** 2
        - 2 * np.outer(r, r)[:, :, None] * x
    )
    weight = np.outer(a, a)[:, :, None] * (w * eval_legendre(p["d"], x)) / (2 * pi)
    result = [same(p)]
    for t in v * np.arange(1, n):
        den = separation - t * t
        plain = np.sum(weight / den)
        slope = np.sum(weight * 2 * t / den**2)
        curvature = np.sum(weight * (2 / den**2 + 8 * t * t / den**3))
        result.append(np.array([[plain, -slope], [slope, -curvature]]))
    return np.array(result)


def blocks(lag):
    # Each lag refers to the first argument's time minus the second's.
    n = len(lag)
    delta = np.arange(n)[:, None] - np.arange(n)
    B = lag[abs(delta)]
    B[delta < 0] = B[delta < 0].transpose(0, 2, 1)
    return B.transpose(0, 2, 1, 3).reshape(n * B.shape[2], -1)


def envelope(p, v):
    """Upper bound for the operator norm on every finite number of cuts."""
    if v <= 2:
        raise ValueError("overlapping light cones at sampled supports")
    N = p["norm2"]
    equal = max(2 * N / pi, np.sqrt(N * p["gradient"])) / 2
    gap = v * v - 4
    sums = np.array(
        [
            zeta(2) / gap,
            2 * v * zeta(3) / gap**2,
            (2 / gap**2 + 8 * v * v / gap**3) * zeta(4),
        ]
    )
    # L1(fY)^2 <= volume(ball) N. Sum both past and future lags.
    cross = 2 * N / (3 * pi) * (sums[0] + 2 * sums[1] + sums[2])
    return equal + cross + N / 2


def detector(cal, index, alpha, n):
    v = cal[0]
    L = records.instrument(cal)[index]
    err = np.sqrt([3.0, 3.0, 3.0 * alpha])
    white = L / err[:, None]
    hbar = 6 * kg.H / v
    p = profile(cal, index)
    lag = lags(p, v, n)
    b = blocks(lag)
    vacuum_eigen = np.linalg.eigvalsh(
        b + 1j * p["norm2"] / 2 * np.kron(np.eye(n), [[0, 1], [-1, 0]])
    )
    if vacuum_eigen.min() < -1e-9:
        raise ArithmeticError("vacuum uncertainty")
    lag[0] += p["norm2"] * np.eye(2) / 2
    noise = hbar * blocks(white @ lag @ white.T)
    upper = hbar * envelope(p, v) * np.linalg.norm(white, 2) ** 2
    eig = np.linalg.eigvalsh(noise)
    if min(eig) < -1.0e-10 or max(eig) > upper or kg.ACTION * upper >= 1:
        raise ArithmeticError("invalid added noise budget")
    cert = dict(
        profile=p,
        same=same(p).diagonal().tolist(),
        uncertainty=min(vacuum_eigen),
        bound=upper,
        maximum=max(eig),
        exact_slack=1 - kg.ACTION * upper,
        primitive_slack=1 - max(eig) / 6,
    )
    return err, noise, cert
