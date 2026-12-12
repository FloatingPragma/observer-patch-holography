"""Forecast repeated exchange phases from optical returns and compare count intervals."""

import numpy as np

from ..atlas import require
from .path import KAPPA

N = 164
COPIES = 2**48
SEED = 612204
LIMIT = 30000
TAIL = 0.01
UNIT = 10**12
WINDOW = np.ones(1)
for _ in range(16):
    WINDOW = np.convolve(WINDOW, np.ones(6) / 6)


def optical(det, face):
    """Unit circulation. Only the local signed magnetic counts enter the prediction."""
    index = det.faces[face]
    E = det.ch.C[:, index].toarray().ravel()
    B = np.zeros(det.ch.F)
    seen = [0]
    for _ in range(2 * N):
        det.step.step(E, B)
        seen.append(round(UNIT * B[index]))
    return np.array(seen, dtype=np.int64)


def forecast(seen, tag, spacing, sign):
    k = np.arange(N)
    curvature = -(tag**2) / (2 * KAPPA) * sign**k * seen[k * spacing] / UNIT
    # Phi(0)=Phi(1)=0, second central difference fixed by pulse k.
    return np.r_[0.0, np.cumsum(np.cumsum(curvature[:-1]))]


def extract(z):
    """Product with reverse traversal cancels the splitting-path phase."""
    return 0.5 * np.unwrap(np.angle(z[:, 1] * z[:, 2] / z[:, 0] ** 2))


def sample(z, rng):
    v = np.stack([z.real, z.imag], axis=2)
    prob = (1 + v) / 2
    require(prob.min() >= -1e-14 and prob.max() <= 1 + 1e-14, "Unphysical count")
    return rng.binomial(COPIES, np.round(np.clip(prob, 0, 1), 8))


def intervals(counts):
    v = 2 * counts / COPIES - 1
    z = v[:, :, 0] + 1j * v[:, :, 1]
    radius = 2 * np.sqrt(np.log(2 * LIMIT / TAIL) / COPIES) + np.sqrt(2) * 1e-8
    require(np.min(abs(z)) > radius, "No contrast")
    arg = np.arcsin(radius / abs(z))
    err = arg[:, 0] + (arg[:, 1] + arg[:, 2]) / 2
    return extract(z), err


def bounded(value, radius):
    return [float(value - radius), float(value + radius)]


def slope(data, err, tag, start):
    # Positive weights W estimate the mean first difference. Moving the
    # difference onto W avoids overcounting the shared phase errors.
    weights = np.r_[0.0, WINDOW] - np.r_[WINDOW, 0.0]
    end = start + len(weights)
    shift = weights @ data[start:end]
    uncertainty = abs(weights) @ err[start:end]
    transient = tag**2 / (2 * KAPPA) * np.sqrt(8) / 3**16
    return bounded(shift, uncertainty + transient)


def decode(counts, predicted, tag, spacing, sign, rate):
    y, err = intervals(counts)
    error = abs(predicted - y)
    index = np.arange(len(y))
    optical_error = (tag**2 / (2 * KAPPA)) * index * (index - 1) / (4 * UNIT)
    require(np.all(error <= err + optical_error), "Optical phase forecast failed")
    on = 14 // spacing
    row = dict(
        quadrature_counts_at_echo=counts[on].tolist(),
        predicted_echo=float(predicted[on]),
        echo=bounded(y[on], err[on]),
        min_visibility=float(np.min(np.linalg.norm(2 * counts / COPIES - 1, axis=2))),
        max_prediction_residual=float(np.max(error)),
        secular=rate,
    )
    if sign < 0:
        require(max(err) < 0.01, "Aliased phase")
        blocks = [slope(y, err, tag, start) for start in (0, 82)]
        require(all(lo <= rate <= hi for lo, hi in blocks), "Unresolved secular slope")
        row["first"], row["held"] = blocks
    return row
