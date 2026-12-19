"""Uniform upper envelope for the log likelihood on a square of phases."""

import numpy as np

DEPTH = 10
N = 2**DEPTH
TAU = 2 * np.pi
RATIO = (3 + np.sqrt(5)) / 2
W = TAU / 12
NOMINAL = np.array([W, W * RATIO])
LIMIT = np.log(100.0)
PAD = 1.01e-6
SAFETY = 1e-7


def probabilities(c, phases):
    a, b = phases
    return np.abs(c @ np.exp(-1j * np.array([0, a, b]))) ** 2


def prob_sign(p, s):
    return np.where(s > 0, p, 1 - p)


def lower(c, s):
    q = prob_sign(probabilities(c, NOMINAL), s)
    if np.any(q <= PAD):
        raise ValueError("numerator unresolved")
    return float(np.log(q - PAD).sum() - SAFETY)


def harmonics(c, s):
    a, b, d = c.T
    constant = (1 - s) / 2 + s * (abs(c) ** 2).sum(1)
    return (constant, s * b * a.conj(), s * d * a.conj(), s * b * d.conj())


def upper(terms, centers, h):
    """The denominator may rise no higher anywhere at sup distance h."""
    constant, x, y, z = terms
    u, v = np.exp(-1j * centers.T)[:, :, None]
    xy = u * x[None, :]
    yz = v * y[None, :]
    zx = (u * v.conj()) * z[None, :]
    q0 = constant + 2 * (xy.real + yz.real + zx.real) + PAD
    if np.any(q0 <= 0):
        raise ValueError("invalid chance")
    da = 2 * ((xy.imag + zx.imag) / q0).sum(1)
    db = 2 * ((yz.imag - zx.imag) / q0).sum(1)
    curvature = abs(x) + abs(y) + 4 * abs(z)
    bound = (
        np.log(q0).sum(1) + h * (abs(da) + abs(db)) + h * h * (curvature / q0).sum(1)
    )
    if not np.isfinite(bound).all():
        raise ValueError("overflow")
    return bound + SAFETY


def cells(c, s):
    threshold = lower(c, s) - LIMIT
    terms = harmonics(c, s)
    candidates = np.array([[0, 0]])
    counts = []
    for depth in range(1, DEPTH + 1):
        step = TAU / 2**depth
        candidates = (
            2 * candidates[:, None, :] + np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
        ).reshape(-1, 2)
        pieces = []
        for k in range(0, len(candidates), 256):
            piece = candidates[k : k + 256]
            bounds = upper(terms, (piece + 0.5) * step, step / 2)
            pieces.append(piece[bounds > threshold])
        candidates = np.concatenate(pieces)
        counts.append(len(candidates))
    return candidates, counts


def cover(indices):
    runs = []
    for k in sorted(set(map(int, indices))):
        if not runs or runs[-1][1] != k:
            runs.append([k, k + 1])
        else:
            runs[-1][1] += 1
    return runs


def strips(candidates):
    bands = {}
    for i, j in candidates:
        bands.setdefault(int(i), []).append(int(j))
    return [[i, *cover(js)] for i, js in sorted(bands.items())]


def duration(candidates):
    """Project the outer cover along the physical rate curve over one triplet turn."""
    h = 12.0 / N
    intervals = []
    for i, j in candidates:
        for m in range(3):
            lo = max(i * h, (j * h + 12 * m) / RATIO)
            hi = min((i + 1) * h, ((j + 1) * h + 12 * m) / RATIO)
            if lo <= hi + 1.0e-12:
                intervals.append((max(0.0, lo - 1.0e-12), min(12.0, hi + 1.0e-12)))
    merged = []
    for a, b in sorted(intervals):
        if not merged or a > merged[-1][1]:
            merged.append([float(a), float(b)])
        elif b > merged[-1][1]:
            merged[-1][1] = float(b)
    return merged
