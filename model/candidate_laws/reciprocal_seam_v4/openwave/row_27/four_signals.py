"""Compare a boundary of the v4 response order with an exterior light test."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..row_26 import shell_readout as shell
from ..row_28 import pair_chart as h

OUT = Path(__file__).with_suffix(".json")
RAD = 3 / 8
CENTER = 0.5 / sqrt(1 - RAD**2)
GAMMA, SPEED = 5 / 4, 3 / 4
STEP = 1 / 32
DIRECTIONS = np.array([-1, 1, -1, 1])
WEIGHTS = np.outer([1, 1, -1, -1], [1, 1, -1, -1])


def places(step=STEP, radial=2, split=0.0):
    """Two equally likely field sectors. Component 0 is m. The other three are spatial."""
    x = np.zeros((8, 2, 4))
    x[:4, :, 0] = DIRECTIONS[:, None] * np.array([1, 1, GAMMA, GAMMA])[:, None]
    x[2:4, :, 1] = np.array([-SPEED, SPEED])[:, None]
    x[4:6, :, 2] = np.array([1, -1])[:, None]
    x[6:, :, 3] = np.array([1, -1])[:, None]
    x[3, :, 0] = sqrt(GAMMA**2 + 2 * split**2 + 2 * split)
    x[3, :, 2] = [split, -split]
    x[3, :, 3] = -split
    origin = np.zeros(4)
    origin[0] = 1
    origin[radial] = RAD
    return CENTER * (origin + step * x)


def prepare(x):
    m = x[0]
    if not np.linalg.norm(x[1:]) < m < 1:
        raise ValueError("invalid launch")
    k = np.einsum("i,ijk->jk", x, h.r.PAULI) / 2
    return (h.r.Q @ k @ h.r.Q.T + (1 - m) * h.r.pure(h.r.S)) / 2


def order(points):
    diff = points[:4, None] - points[None, 4:]
    return DIRECTIONS[:, None, None] * diff[..., 0] - np.linalg.norm(
        diff[..., 1:], axis=-1
    )


def monitor(data, pair, launches):
    stops = h.STOPS[pair]
    bank = h.calibration(data, pair, stops)
    rates = np.stack([h.rates(data, pair, stops, row) for row in launches])
    fit = np.linalg.solve(bank, rates.T).T
    held = h.calibration(data, "24", h.TESTS["24"])
    points = 2 * fit.reshape(8, 2, 4)
    return dict(
        rates=rates.tolist(),
        held24=(fit @ held.T).tolist(),
        coordinates=points.tolist(),
        gap=order(points).min(axis=-1).tolist(),
        gap_error_gain=4
        * (1 + sqrt(3))
        * float(np.linalg.norm(np.linalg.inv(bank), np.inf)),
    )


def records():
    digest = h.sha256(h.MANIFEST.read_bytes()).hexdigest()
    if digest != h.r.v.o.ci.g.PIN or tuple(h.r.v.FIELDS) != (0, -1):
        raise ValueError("wrong release or fields")
    key, homes = h.r.v.find(h.r.md.GROUP)
    data = [h.taps(key, f) for f in h.r.v.FIELDS]
    correlated = places(split=1 / 8)
    rows = {}
    for name, x in [
        ("common", places()),
        ("split", correlated),
        ("shuffled", np.repeat(correlated.mean(axis=1, keepdims=True), 2, axis=1)),
    ]:
        launches = [[prepare(a) for a in row] for row in x]
        held = np.stack([h.rates(data, "24", h.TESTS["24"], row) for row in launches])
        rows[name] = dict(
            rates24=held.tolist(),
            pairs={p: monitor(data, p, launches) for p in h.STOPS},
        )
    return dict(
        manifest_sha256=digest,
        group=h.r.md.GROUP,
        homes=homes.tolist(),
        fields=list(h.r.v.FIELDS),
        writes={**{p: list(s) for p, s in h.STOPS.items()}, "24": list(h.TESTS["24"])},
        trials=rows,
    )


def average(a, b):
    """Line average of m/|r| between blank endpoints, including radial chords."""
    u, v = a[1:], b[1:]
    p, q = np.linalg.norm(u), np.linalg.norm(v)
    length = np.linalg.norm(v - u)
    if not 0 < length < p + q:
        raise ValueError("require a positive chord away from the source")
    offset = u @ (v - u) / length
    slope = (b[0] - a[0]) / length
    j = log((p + q + length) / (p + q - length))
    return ((a[0] - offset * slope) * j + slope * (q - p)) / length


def jacobian(x):
    """d of the sixteen blank interval squares under independent endpoint moves."""
    a = np.zeros((4, 4, 8, 4))
    for i in range(4):
        for j in range(4):
            d = 2 * (x[i] - x[4 + j]) * np.array([-1, 1, 1, 1])
            a[i, j, i] = d
            a[i, j, 4 + j] = -d
    return a.reshape(16, 32)


def light(step=STEP, radial=2):
    x = places(step, radial)[:, 0]
    lengths = abs(x[:4, None, 0] - x[None, 4:, 0])
    integral = np.array([[average(a, b) for b in x[4:]] for a in x[:4]])
    response = 4 * lengths**2 * integral
    contrast = float(np.sum(WEIGHTS * response))
    j = jacobian(x)
    motion, _, rank, _ = np.linalg.lstsq(j[:-1], -response.ravel()[:-1], rcond=None)
    residual = response.ravel() + j @ motion
    convert = 2 * lengths[-1, -1] * x[3, 0]
    return dict(
        step=step,
        radial_axis=radial,
        reference=x.tolist(),
        interval_slopes=response.tolist(),
        contrast=contrast,
        proper_arrival_slope=contrast / convert,
        rank=int(rank),
        moved_residuals=residual.tolist(),
        error_gain=float(2 * lengths.sum() / convert),
    )


def report():
    forecasts = [light(s) for s in (1 / 16, STEP, 1 / 64)]
    coeff = forecasts[1]["proper_arrival_slope"]
    return dict(
        scope="Separate v4 terminal readings and conditional light predictions. No conversion of preparations into events.",
        responses=records(),
        shell_sha256=h.sha256(shell.OUT.read_bytes()).hexdigest(),
        forecasts=forecasts,
        rotated=light(radial=1),
        pulses=[
            dict(width=b, energy=e, eta_arrival_slope=coeff * e / 4)
            for b in shell.p.WIDTHS
            for e in [shell.p.M0 * shell.p.energy(b)[0]]
        ],
        recorded_light_contrast=None,
        physical_coupling=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
