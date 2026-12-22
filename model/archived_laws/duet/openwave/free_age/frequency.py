"""Numerically bracket all constant steps consistent with the observed records."""

from math import log, pi

import numpy as np

from .carrier import BETA

LIMIT = -log(100)


def bins(coeffs):
    # Each amplitude may be multiplied by any monomial of unit modulus.
    # Keep polynomials of comparable degree together.
    for scale in sorted(set((len(v) - 1).bit_length() for v in coeffs)):
        selected = [c for c in coeffs if (len(c) - 1).bit_length() == scale]
        size = max(map(len, selected))
        matrix = np.zeros((len(selected), size), complex)
        for row, c in zip(matrix, selected, strict=True):
            offset = (size - len(c)) // 2
            row[offset : offset + len(c)] = c
        k = np.arange(size) - size // 2
        ab = abs(matrix)
        # For b=|u|² we have |b''|/2 <= |u'|² + |u||u''|.
        remainder = (ab @ abs(k)) ** 2 + ab.sum(axis=1) * (ab @ (k**2))
        target = abs(matrix @ np.exp(-1j * k * BETA)) ** 2
        assert target.min() > 1e-18
        yield matrix, k, remainder, target


def bound(blocks, centres, h):
    # Tangent inequality for log(b). Sum first derivatives BEFORE taking abs.
    total = np.zeros(len(centres))
    derivative = np.zeros(len(centres))
    score = np.zeros(len(centres))
    for matrix, k, curvature, target in blocks:
        z = np.exp(-1j * k[:, None] * centres[None, :])
        u = matrix @ z
        v = matrix @ ((-1j * k[:, None]) * z)
        mass = abs(u) ** 2
        enlarged = mass + (h * h * curvature)[:, None]
        total += np.log(enlarged / target[:, None]).sum(axis=0)
        derivative += (2 * (u.conj() * v).real / enlarged).sum(axis=0)
        score += np.log(mass / target[:, None]).sum(axis=0)
    return score, total + h * abs(derivative)


def invert(coeffs, deficit=0.0):
    blocks = list(bins(coeffs))
    # A parent of width 2h is divided into two children of width h.
    active = np.array([0.0])
    h = pi
    lo = -np.inf
    estimate = None
    eliminated = -np.inf
    while h > 0.00001:
        h /= 2
        grid = np.sort(np.r_[active - h, active + h])
        both = np.vstack(
            [
                np.array(bound(blocks, grid[i : i + 64], h)).T
                for i in range(0, len(grid), 64)
            ]
        )
        score, upper = both.T - deficit
        # Also retain any interval which could improve the current maximum.
        keep = upper >= min(LIMIT, max(lo, float(max(score)))) - 1e-6
        if not keep.all():
            eliminated = max(eliminated, float(max(upper[~keep])))
        active = grid[keep]
        assert len(active)
        if max(score) > lo:
            lo = float(max(score))
            estimate = float(grid[np.argmax(score)])
    active = grid[upper >= LIMIT - 1e-6]
    cuts = 1 + np.where(np.diff(active) > 3 * h)[0]
    bands = [
        [float(g[0] - h), float(g[-1] + h)] for g in np.split(active, cuts) if len(g)
    ]
    return dict(
        varying=len(coeffs),
        bands=bands,
        mesh=2 * h,
        best_sampled_step=estimate,
        sampled_log_gain=lo,
        upper_log_gain=max(eliminated, float(max(upper))),
        threshold=LIMIT,
    )
