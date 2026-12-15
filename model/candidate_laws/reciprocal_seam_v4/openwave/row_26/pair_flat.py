"""Signed pair ranges on the ABCDF pilot. Run as a module for checks and receipt."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import spot_metric as m

OUT = Path(__file__).with_suffix(".json")
C = np.array([1, -1, -1, 1, 0])


def corrected(weights, distances):
    pair = weights @ distances @ weights.T
    offset = np.diag(pair) / 2
    return pair - offset[:, None] - offset[None, :]


def closure(d):
    return d[0, 1] + d[0, 2] - d[0, 3] - d[1, 2] + d[1, 3] + d[2, 3]


def scalar(d, grad, hess):
    # Ambient form on differences of weights. Project second derivatives
    # orthogonally off the three tangents before the Gauss contraction.
    b = -d / 2
    inv = np.linalg.inv(grad @ b @ grad.T)
    normal = b - b @ grad.T @ inv @ grad @ b
    ii = np.einsum("ija,ab,klb->ijkl", hess, normal, hess)
    return np.einsum("ij,kl,ijkl->", inv, inv, ii - ii.swapaxes(1, 3))


def report():
    sites = m.stations()[m.INDEX]
    centres = np.array([m.feature(v) for v in sites])
    inv = np.linalg.inv(centres)
    x = m.CENTRE
    h = C @ centres[:, -1]
    assert abs(h - 2 * (1 + 1 / np.sqrt(5))) < 1e-14
    assert np.max(abs(inv[-1] - C / h)) < 1e-14
    d = ((sites[:, None] - sites[None, :]) ** 2).sum(2)
    grad = inv[1:4] + 2 * x[:, None] * inv[-1]
    hess = 2 * np.eye(3)[:, :, None] * inv[-1]

    # Recover the pilot weights at the centre and three nearby launches.
    step = 0.018
    points = np.vstack((x, x + step * np.eye(3)))
    targets = np.array([m.feature(v) for v in points])
    amps = targets @ m.settings()
    ports = np.hstack((amps.real, amps.imag)) @ m.pilot().T
    w = ports[:, :5]
    assert w.min() < 0
    assert np.max(abs(w @ centres - targets)) < 1e-13
    assert np.max(abs(w[:, 1:] - ports[:, 5:9])) < 1e-13
    assert abs(closure(d)) < 1e-13

    # Unit change in the weights bends the launch coordinate along e_A.
    # Its derivative is identity at the centre. Finite chords do change.
    tilt = np.array([1, -1, 0, 0, 0])
    shifted = w + (points[:, 0] - x[0])[:, None] ** 2 * tilt
    dd = corrected(shifted, d)
    mu = shifted @ sites
    assert np.max(abs(dd - ((mu[:, None] - mu[None, :]) ** 2).sum(2))) < 1e-13
    gram = (dd[0, 1:] + dd[1:, 0, None] - dd[1:, 1:]) / 2
    ratio = np.sqrt(np.linalg.det(gram)) / step**3
    assert abs(ratio - (1 + step)) < 1e-9
    hh = hess.copy()
    hh[0, 0] += 2 * tilt
    assert abs(scalar(d, grad, hh)) < 1e-12

    # Vary all ten squared distances one at a time. Include a signed
    # weight change with arbitrary linear and quadratic launch terms.
    basis = np.eye(5) - np.eye(5)[0]
    velocity = basis[1:4]
    bend = np.array([[basis[(a + b) % 5] for a in range(3)] for b in range(3)])
    t = 1e-16j
    coefficients = {}
    for i, j in combinations(range(5), 2):
        change = np.zeros_like(d)
        change[i, j] = change[j, i] = 1
        slope = (
            scalar(d + t * change, grad + t * velocity, hess + t * bend).imag / t.imag
        )
        assert abs(slope - 24 * closure(change) / h**2) < 1e-11
        coefficients[m.SUPPORT[i] + m.SUPPORT[j]] = int(closure(change))

    # One-sided four-coordinate calibration with a resolvable signal.
    z = centres[:, -1]
    lift = (z[:, None] - z[None, :]) ** 2
    assert abs(closure(lift) - h**2) < 1e-12
    t = 0.01
    r = scalar(d + t * lift, grad, hess)
    u = 4 * t * (x @ x)
    assert abs(r - 8 * t * (3 + u) / (1 + u) ** 2) < 1e-12
    return dict(
        scope="Signed pair calibration on the five pilot stations. Perturbations are controls.",
        manifest_sha256=m.reg.DIGEST,
        stations=dict(zip(m.SUPPORT, [m.sid(i) for i in m.SUPPORT], strict=True)),
        finite_step=step,
        displaced_chord_volume_ratio=round(float(ratio), 8),
        displacement_centre_scalar=0,
        scalar_slope_per_closure=round(float(24 / h**2), 10),
        closure_coefficients=coefficients,
        lift=t,
        lifted_centre_scalar=round(float(r), 10),
        lift_initial_slope=24,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
