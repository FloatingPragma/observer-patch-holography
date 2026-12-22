"""Optional Rise test source. Readout has no access to the reference or spins."""

from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix, diags

WIDTH = 3
UNIT = 1 << 24
SOURCE = 0
# Half a position bin, with slack for the binary64 arithmetic on the bounded stencil.
BIN_ERROR = 0.5001


def _stencil(surface):
    """Return 2I - delta² K, the calibrated angular step squared and a CFL bound."""
    i, j = surface.edges.T
    area = surface.area
    w = coo_matrix((surface.weight, (i, j)), shape=(len(area),) * 2).tocsr()
    w += w.T
    degree = np.asarray(w.sum(axis=1)).ravel()
    inv = diags(area**-0.5)
    d2 = (sqrt(1.5) / (3 * surface.radius)) ** 2
    b = diags(np.full(len(area), 2 - d2 / 4)) - inv @ (diags(degree) - w) @ inv / 9
    return b.tocsr(), d2, d2 / 4 + 2 * np.max(degree / area) / 9


class Probe:
    """Two independent forward waves with a common displacement launch."""

    def __init__(self, surface):
        self.b, self.d2, self.bound = _stencil(surface)
        self.prev = np.zeros((len(surface.area), 2), dtype=np.int32)
        self.now = self.prev.copy()
        self.age = 0

    def step(self, age, a):
        """At active service age record both closing positions and opening launch."""
        a = float(a)
        if age != self.age + 1:
            raise ValueError("expected successive active services from age 1")
        if not 0 <= a <= 8 or self.bound + self.d2 * a**2 >= 4:
            raise ValueError("mass outside service range or unstable step")
        pulse = np.zeros(len(self.now), dtype=np.int32)
        if age == 1:
            pulse[SOURCE] = UNIT
            self.now[:] = pulse[:, None]
        closing = self.b @ self.now - self.prev
        closing[:, 0] -= (self.d2 * a**2) * self.now[:, 0]
        closing = np.rint(closing)
        if not np.all(np.abs(closing) < 2**31):
            raise OverflowError("test wave exceeds the signed position budget")
        self.prev, self.now = self.now, closing.astype(np.int32)
        self.age = age
        return np.column_stack((self.now, pulse))


def _analyse(surface, measurements):
    y = np.asarray(measurements, dtype=float)
    if y.ndim != 3 or y.shape[1:] != (len(surface.area), WIDTH) or len(y) < 1:
        raise ValueError("expected active measurements [age, corner, channel]")
    if not (np.all(np.abs(y) < 2**31) and np.array_equal(y, np.rint(y))):
        raise ValueError("invalid signed fixed point reports")
    launch = y[0, :, 2]
    if launch[SOURCE] != UNIT or np.count_nonzero(y[:, :, 2]) != 1:
        raise ValueError("expected one registered launch")
    b, d2, _ = _stencil(surface)
    near = b[SOURCE].toarray().ravel() != 0
    near[SOURCE] = True
    local = b[near]
    held = (np.asarray(abs(local).sum(axis=0)).ravel() == 0) & ~near
    # Only the first two rings enter the fit. The second ring supplies edge data.
    initial = np.repeat(launch[:, None], 2, axis=1)
    x = np.concatenate((np.zeros_like(initial)[None], initial[None], y[:, :, :2]))
    centre = x[1:-1, near]
    residual = np.stack([local @ v for v in x[1:-1]]) - x[:-2, near] - y[:, near, :2]
    scale = d2 * np.sum(centre**2, axis=1)
    if np.any(scale == 0):
        raise ValueError("no resolved incident field near the launch")
    m2 = np.sum(centre * residual, axis=1) / scale
    err = BIN_ERROR * np.sum(np.abs(centre), axis=1) / scale
    return m2, err, held, b, d2, x


def read(surface, measurements):
    """Estimate signed M² at every active age, including the launch and last age."""
    return _analyse(surface, measurements)[0][:, 0]


def audit(surface, measurements):
    """Check the held receivers using a full trajectory predicted from launch only."""
    m2, err, held, b, d2, x = _analyse(surface, measurements)
    if not np.any(held):
        raise ValueError("no held corners")
    names = ("inferred", "unit", "zero", "frozen_opening")
    alternatives = np.column_stack(
        (m2[:, 0], np.ones(len(m2)), np.zeros(len(m2)), np.full(len(m2), m2[0, 0]))
    )
    prev = np.zeros((b.shape[0], len(names)))
    now = np.repeat(x[1, :, :1], len(names), axis=1)
    predicted = []
    for masses in alternatives:
        prev, now = now, np.rint(b @ now - prev - (d2 * masses) * now)
        predicted.append(now[held])
    target = x[2:, held, 0]
    control = x[2:, held, 1]
    if not np.any(target) or not np.any(control):
        raise ValueError("no resolved transfer to held corners")
    predicted = np.asarray(predicted)
    rel = np.sqrt(
        np.sum((predicted - target[:, :, None]) ** 2, axis=(0, 1)) / np.sum(target**2)
    )
    # A separate local consistency test uses the actual received neighbours.
    previous = x[1:-1, held, 0]
    residual = (b[held] @ x[1:-1, :, 0].T).T - x[:-2, held, 0] - target
    discrepancy = abs(residual - d2 * m2[:, :1] * previous)
    tolerance = BIN_ERROR + d2 * err[:, :1] * abs(previous)
    return {
        "ages": len(m2),
        "held_corners": int(held.sum()),
        "held_nonzero": int(np.count_nonzero(np.any(target, axis=0))),
        "first_held_age": int(np.flatnonzero(np.any(target, axis=1))[0]) + 1,
        "max_m2_error_bound": float(err[:, 0].max()),
        "max_control_abs_m2": float(np.max(np.abs(m2[:, 1]))),
        "max_control_error_bound": float(err[:, 1].max()),
        "control_within_rounding": bool(np.all(np.abs(m2[:, 1]) <= err[:, 1])),
        "held_control_max_bin_error": float(
            np.max(np.abs(predicted[:, :, 2] - control))
        ),
        "held_step_failures": int(np.count_nonzero(discrepancy > tolerance)),
        "held_relative_rms": dict(zip(names, map(float, rel))),
    }
