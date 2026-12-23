"""Certify a common split for both ends of a reciprocal crossing."""

import numpy as np

from .. import clock
from .certificate import Spectrum, angles

HALF = clock.LOW / 2
CHARS = Spectrum(4)
SLOPE = CHARS.ix @ np.array([[1, 0], [0, 1], [0, -1], [-1, 0], [0, 0]])
BASE = CHARS.vector(np.array([0.0, 0.0, HALF, HALF, clock.RHO * clock.LOW]))
ORDINARY = CHARS.vector(angles(4, "spindle"))


def reciprocal(data):
    _, book = np.unique(data["booking"], return_inverse=True)
    t = data["write"]
    a, b = data["source"], data["end"]
    if not (
        (a >= 0)
        & (a < 320)
        & (b >= 0)
        & (b < 320)
        & (a != b)
        & (t >= 2)
        & (t <= clock.STOP)
    ).all():
        raise ValueError("invalid single hop")
    report = (book.ravel() * (clock.STOP + 1) + t) * 320
    keys = report + b
    if not (np.diff(keys) > 0).all():
        raise ValueError("unordered or duplicate destination")
    i = np.flatnonzero(a < b)
    j = np.searchsorted(keys, report[i] + a[i])
    j = np.minimum(j, len(keys) - 1)
    keep = (keys[j] == report[i] + a[i]) & (a[j] == b[i])
    pair = np.column_stack((i[keep], j[keep]))
    if np.unique(pair).size != pair.size:
        raise ValueError("repeated leg")
    return pair


def value(terms, xy):
    rot = BASE * np.exp(-1j * (xy @ SLOPE.T))
    amplitude = (terms * rot[:, None, :]).sum(axis=2)
    jacobian = 2 * np.real(
        amplitude.conj()[:, :, None] * ((terms * rot[:, None, :]) @ (-1j * SLOPE))
    )
    gap = abs(amplitude) ** 2 - abs(terms @ ORDINARY) ** 2
    return gap, jacobian


def inverse(j):
    a, b = j[:, 0, :].T
    c, d = j[:, 1, :].T
    det = a * d - b * c
    inv = np.stack((d, -b, -c, a), axis=-1).reshape(-1, 2, 2)
    return inv / np.where(abs(det) > 1.0e-12, det, 1.0)[:, None, None]


def infnorm(m):
    return abs(m).sum(axis=2).max(axis=1)


def certify(terms, xy, error):
    """The map x -> x - R f(x) carries the closed square into itself."""
    gap, j = value(terms, xy)
    r = inverse(j)
    norm = infnorm(r)
    residual = infnorm(np.eye(2) - r @ j)
    size = abs(terms).sum(axis=2).max(axis=1) ** 2
    constant = norm * (abs(gap).max(axis=1) + 2 * error)
    radius = 4 * constant + 1.0e-12
    inside = radius < np.minimum(xy, HALF - xy).min(axis=1)
    # Strict slack on the inward bound and the inverse check.
    slope = residual + 8 * size * radius * norm
    passed = inside & (residual < 0.01) & (slope < 0.5)
    return passed, radius, size


def solve(terms, parity, error):
    xy = np.full((len(terms), 2), HALF / 2)
    for _ in range(10):
        gap, j = value(terms, xy)
        change = (inverse(j) @ gap[:, :, None])[:, :, 0]
        xy = np.clip(xy - change, 0, HALF)
    passed, radius, size = certify(terms, xy, error)
    other = terms.copy()
    other[:, :, -1] *= np.where(parity, 1j, -1j)
    delta, _ = value(other, xy)
    margin = abs(delta) - (4 * size * radius + 2 * error)[:, None]
    return xy, passed, margin


def experiment(data, error):
    pairs = reciprocal(data)
    passes = []
    margins = []
    centers = []
    for start in range(0, len(pairs), 4096):
        part = pairs[start : start + 4096]
        xy, keep, margin = solve(data["terms"][part], data["end"][part] % 2, error)
        passes.append(keep)
        centers.append(xy)
        margins.append(margin)
    passed = np.concatenate(passes)
    margin = np.vstack(margins).max(axis=1)
    xy = np.vstack(centers)
    useful = passed & (margin > 0.01)
    answer = dict(
        pairs=len(pairs), certified=int(passed.sum()), other_phase=int(useful.sum())
    )
    if useful.any():
        i = np.flatnonzero(useful)[0]
        at = pairs[i, 0]
        answer["first"] = dict(
            booking=str(data["booking"][at]),
            write=int(data["write"][at]),
            homes=data["end"][pairs[i]].tolist(),
            center=xy[i].tolist(),
            margin=float(margin[i]),
        )
    return answer
