"""Estimate directed local slopes from recorded drift, then test their transpose."""

from dataclasses import dataclass, replace

import numpy as np
from scipy.sparse import csr_matrix


def sides(faces):
    f = np.asarray(faces)
    pairs = np.stack((f.ravel(), np.roll(f, -1, axis=1).ravel()), axis=1)
    return np.unique(np.sort(pairs, axis=1), axis=0)


@dataclass(frozen=True)
class Response:
    edges: np.ndarray
    slope: csr_matrix
    pin: float
    gain: float

    def advance(self, rate, close, pin, transfer=None):
        """One count. The optional transfer is signed and belongs to the new count."""
        force = -close if transfer is None else self.gain * transfer - close
        new = rate + self.slope.T @ force - self.pin * pin
        return new, close + self.slope @ new, pin + self.pin * new


def inner(a, b):
    return float(np.sum(a * b))


def fit(faces, tape, flux, *, common=False):
    """Only one training record. No clock rate, chart weights or noise variance."""
    edges = sides(faces)
    i, j = edges.T
    start, rate, stop, impulse = np.moveaxis(tape["rate"], -1, 0)
    if len(rate) < 2 or np.any(impulse):
        raise ValueError("need consecutive no-pulse reports")
    change = tape["close"] - (tape["lo"] + tape["hi"]) / 2
    x, y = rate[:, i], rate[:, j]
    if common:
        diff = x - y
        single = inner(diff, change) / inner(diff, diff)
        coef = np.tile([single, -single], (len(edges), 1))
    else:
        # Batched two-column least squares, allowing either sign at each endpoint.
        design = np.stack((x.T, y.T), axis=2)
        transpose = design.transpose(0, 2, 1)
        coef = np.linalg.solve(transpose @ design, transpose @ change.T[:, :, None])[:, :, 0]
    slope = csr_matrix((coef.ravel(), edges.ravel(), np.arange(0, edges.size + 1, 2)),
                       shape=(len(edges), rate.shape[1]))
    pin = inner(stop - start, rate) / inner(rate, rate)
    residual = np.diff(rate, axis=0).T + slope.T @ tape["close"][:-1].T + pin * stop[:-1].T
    driver = slope.T @ flux[1:].T
    denom = inner(driver, driver)
    if not denom:
        raise ValueError("unresolved transfer coefficient")
    return Response(edges, slope, pin, inner(driver, residual) / denom)


def forecasts(model, tape, flux, horizon):
    """Non-overlapping intervals. Reset only at the start of each interval."""
    if horizon <= 0:
        raise ValueError("positive horizon required")
    _, rates, pins, _ = np.moveaxis(tape["rate"], -1, 0)
    starts = np.arange(0, len(rates) - horizon, horizon)
    for first in range(0, len(starts), 128):
        t = starts[first:first+128]
        rate, close, pin = rates[t].T, tape["close"][t].T, pins[t].T
        for step in range(1, horizon + 1):
            transfer = None if flux is None else flux[t + step].T
            rate, close, pin = model.advance(rate, close, pin, transfer)
        yield t, rate.T


def score(local, common, faces, tape, flux, horizon):
    """Compare errors per held rate, without counting corners as independent runs."""
    if horizon <= 0:
        raise ValueError("positive horizon required")
    if not np.array_equal(sides(faces), local.edges) or not np.array_equal(
            common.edges, local.edges):
        raise ValueError("different comparison addresses")
    rate = tape["rate"][:, :, 1]
    starts = np.arange(0, len(rate) - horizon, horizon)
    if not len(starts):
        return dict(horizon=horizon, intervals=0, mse=None)
    diff = rate[starts+horizon] - rate[starts]
    mse = dict(hold=inner(diff, diff) / diff.size)
    for key, model, drive in (
        ("blind", local, None),
        ("blind_common", common, None),
        ("given_transfer", local, flux),
        ("common", common, flux),
        ("reverse", replace(local, gain=-local.gain), flux),
        ("no_pin", replace(local, pin=0.0), flux),
    ):
        total = 0.0
        for t, predicted in forecasts(model, tape, drive, horizon):
            error = predicted - rate[t+horizon]
            total += inner(error, error)
        mse[key] = total / diff.size
    return dict(horizon=horizon, intervals=len(starts), mse=mse)
