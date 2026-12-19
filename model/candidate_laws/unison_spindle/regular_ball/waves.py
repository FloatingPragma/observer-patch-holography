"""Smooth interior continuation, with a separate metric calculation of volume."""

import numpy as np
from scipy.special import expit, spherical_jn

from . import station

START, END = 4.22, 4.30
REACH = 1.07


def switch(x):
    z = np.clip((x - START) / (END - START), 0.0, 1.0)
    with np.errstate(divide="ignore"):
        return expit(1 / (1 - z) - 1 / z)


def wave(cal, Q, U, n, s):
    """Plane amplitudes at phases s=u-n.x. The ball starts empty."""
    speed, _, (ell, q, _, _, radial_norm, _, _) = cal
    if speed - END <= REACH or START - REACH <= np.pi:
        raise ValueError("insufficient transit time")
    if Q.shape != U.shape or Q.shape[1] != 8:
        raise ValueError("wave coefficients")
    index = np.clip(np.floor(s / speed).astype(int), 0, len(Q))
    harmonics = station.harmonics(n) * (1j**ell) / np.sqrt(radial_norm)

    def waves(j):
        if not len(Q):
            return np.zeros_like(s)
        phase = s - j * speed
        a = np.maximum(j - 1, 0)
        z = (Q[a] - 1j * U[a] / q) * np.exp(1j * phase[:, None] * q)
        return np.where(j > 0, (z * harmonics).real.sum(axis=1), 0.0)

    w = switch(s - index * speed)
    return (1 - w) * waves(index) + w * waves(np.minimum(index + 1, len(Q)))


def metric_volume(centre, R, p, order=10):
    """Integrate the spatial metric directly using the two plane directions.

    At cuts the free profiles have constant frequency. After removing pure
    gauge the projected kernel has a finite limit even for coincident directions.
    """
    ell, q, _, _, radial_norm, _, _ = p
    n, w = station.sphere_rule(order)
    a = n @ n.T
    phase = n @ centre
    basis = (
        station.harmonics(n) * w[:, None] / (4 * np.pi) * 1j**ell / np.sqrt(radial_norm)
    )
    basis *= np.exp(-1j * phase[:, None] * q)
    wave = np.column_stack([basis, -1j * basis / q])
    result = np.zeros((16, 16))
    for i in (0, 3):
        for j in (0, 3):
            left = np.r_[i : (3 if i == 0 else 8), i + 8 : (11 if i == 0 else 16)]
            right = np.r_[j : (3 if j == 0 else 8), j + 8 : (11 if j == 0 else 16)]
            for eps in (-1, 1):
                k2 = np.maximum(0.0, q[i] ** 2 + q[j] ** 2 + 2 * eps * q[i] * q[j] * a)
                ratio = np.divide(
                    spherical_jn(2, R * np.sqrt(k2)),
                    k2,
                    out=np.full_like(k2, R * R / 15),
                    where=k2 > 1e-12,
                )
                kernel = ratio * (k2 / 3 - eps * q[i] * q[j] * (1 + a))
                rhs = wave[:, right]
                value = wave[:, left].T @ kernel @ (rhs if eps == 1 else rhs.conj())
                result[np.ix_(left, right)] += value.real
    return result * (np.pi * R**3 / 2)


def check_pair(n, m, F, H):
    """Independent contraction of the second derivatives of one pair of waves."""
    k = np.r_[1.0, -n]
    second = np.r_[1.0, -m]
    D = 1 - n @ m
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    K = np.outer(k, k)
    L = np.outer(second, second)
    S = (np.outer(k, second) + np.outer(second, k)) / 2
    # F,H columns contain value, first derivative and second derivative.
    prod = K * F[2] * H[0] + 2 * S * F[1] * H[1] + L * F[0] * H[2]
    diagonal = K * (F[2] * H[0] + 2 * F[1] * H[1] + F[0] * H[2])
    h = np.einsum("ab,ij->abij", S / D + eta / 6, prod) - np.einsum(
        "ab,ij->abij", K / D, diagonal
    )
    ric = (
        np.einsum("cd,dbac->ab", eta, h)
        + np.einsum("cd,dabc->ab", eta, h)
        - np.einsum("cd,abcd->ab", eta, h)
        - np.einsum("cd,cdab->ab", eta, h)
    ) / 2
    source = S * F[1] * H[1] - prod / 6 - eta * np.sum(eta * prod) / 12
    return ric, source
