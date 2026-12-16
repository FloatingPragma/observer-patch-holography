"""Recover the integers before using the surface ruler or either debit."""

from math import acos, log, sin

import numpy as np

from ...read import Unresolved, intersects
from .. import Q, T, reader
from . import ATTEMPTS, SEATS


def counts(rows):
    a = np.asarray(rows)
    if a.shape != (2, 2, 3, 3) or a.dtype.kind not in "iu":
        raise ValueError("Require two axes, two sheets and three complete taps")
    if np.any(a < 0) or np.any(a > ATTEMPTS) or np.any(a.sum(axis=-1) != ATTEMPTS):
        raise ValueError("Inconsistent attempts")
    admitted = ATTEMPTS-a[..., 0].astype(np.int64)
    if np.any(admitted == 0):
        raise Unresolved("No signed deliveries")
    mean = 2*a[..., 2]/admitted-1
    radius = np.sqrt(2*log(2*65536/.01)/admitted)+1e-12
    return mean, radius


def unique(options, name):
    if not options:
        raise Unresolved(f"Inconsistent {name}")
    if len(options) > 1:
        raise Unresolved(f"Ambiguous {name}")
    return options[0]


def register(side, local, error, remote_x, remote_error):
    if side not in (1, -1):
        raise ValueError("Unknown source")
    if np.any(local[:, :2] <= error[:, :2]):
        raise Unresolved("No positive density and current")
    length = np.linalg.norm(local, axis=1)
    tolerance = np.linalg.norm(error, axis=1)
    period = unique([d for d in range(116, 137, 2)
                     if np.all(abs(length-1/(SEATS*d)) <= tolerance)], "period")
    shifts = []
    for (_, a, b), (_, da, db) in zip(local, error):
        candidates = []
        for j in range(-64, 65):
            slope = sin(Q*j/period)/sin(Q)
            if abs(b-slope*a) <= db+abs(slope)*da:
                candidates.append(j)
        shifts.append(unique(candidates, "shift"))
    allowed = []
    for h in range(1, period):
        fringe = sin(2*side*Q*shifts[0]*h/period)
        if abs(remote_x-local[0, 0]*fringe) <= remote_error+abs(fringe)*error[0, 0]:
            allowed.append(h)
    return dict(period=period, shift=shifts, separation=unique(allowed, "separation"))


def predict(frame, side, local, error):
    phase = 2*side*Q*frame["separation"]/frame["period"]
    factor = np.sin(phase*np.array(frame["shift"]))[:, None]
    return factor*local, abs(factor)*error


def reconstruct(side, rows):
    means, widths = counts(rows)
    local, remote = means.transpose(1, 0, 2)
    error, distant = widths.transpose(1, 0, 2)
    frame = register(side, local, error, remote[0, 0], distant[0, 0])
    guess, bound = predict(frame, side, local, error)
    residual = abs(guess-remote).ravel()[1:]
    budget = (bound+distant).ravel()[1:]
    return dict(**frame, held=(residual <= budget).tolist(),
                worst_fraction=float(max(residual/budget)))


def weigh(rows, axes):
    """Only the local taps and the two independent surface colour counts."""
    scores = reader.mean(axes, (2,))
    if np.any((scores <= reader.ERROR) | (scores >= 1-reader.ERROR)):
        raise Unresolved("No calibrated surface speed")
    speeds = [(sin(acos(a+reader.ERROR)/T)/(2*sin(Q/2)),
               sin(acos(a-reader.ERROR)/T)/(2*sin(Q/2))) for a in scores]
    v0, v1 = reader.join(*speeds)
    mean, width = counts(rows)
    estimates = []
    for (d, j, _), (dd, dj, _) in zip(mean[:, 0], width[:, 0]):
        if d <= dd or j <= dj:
            raise Unresolved("Unresolved stationary contrast")
        estimates.append((T*v0*sin(Q)*(d-dd)/(j+dj)-reader.DRIFT,
                          T*v1*sin(Q)*(d+dd)/(j-dj)+reader.DRIFT))
    return reader.join(*estimates)


def compatible(charge, colour):
    return all(charge[k] == colour[k] for k in ("period", "shift", "separation"))


def compare(rest, debits):
    if len(rest) != 2 or len(debits) != 2:
        raise ValueError("Both banks must contribute")
    average = tuple((a+b)/2 for a, b in zip(*debits))
    return dict(direct=average, agrees=bool(intersects(*rest, average)))
