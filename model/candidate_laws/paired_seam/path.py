"""Signed preparations on an enrolled geodesic. All distances below count contacts."""

from dataclasses import dataclass
from math import asin, ceil, pi, sqrt

import networkx as nx
import numpy as np
from scipy.sparse.linalg import eigsh

from ..reciprocal_seam_v5.spheres import preparation
from .cell import weights
from .conversion import empty_reading, read, spectator, trial
from .reader import Band
from .sector import Law, Pair


def route(level=2):
    """Lexicographically first shortest path to the lowest farthest address."""
    graph = preparation(level)["neighbors"]
    net = nx.Graph((x, int(y)) for x, row in enumerate(graph) for y in row)
    distances = nx.single_source_shortest_path_length(net, 0)
    end = max(distances, key=lambda x: (distances[x], -x))
    remaining = nx.single_source_shortest_path_length(net, end)
    owners = [0]
    while owners[-1] != end:
        x = owners[-1]
        owners.append(min(y for y in net[x] if remaining[y] < remaining[x]))
    return tuple(owners)


@dataclass(frozen=True)
class Survey:
    occupied: tuple[float, ...]  # mean fraction of active modes occupied at each home
    signed: tuple[float, ...]  # frequency of either nonzero sign at each home
    spectator: float


def observe(block, size, exposure, law=Law()):
    pair = Pair(law, block, size, closed=False)
    p = pair.endpoints(pair.release(pair.ket(0, 0), exposure))
    population = p.sum(axis=0) + p.sum(axis=1)
    _, _, modes = weights()[block]
    background = empty_reading(block, exposure)
    occupied = background + (1 - 2 * background) * population / (2 * modes)
    off_diagonal = p.copy()
    np.fill_diagonal(off_diagonal, 0)
    signed = off_diagonal.sum(axis=0) + off_diagonal.sum(axis=1)
    return Survey(tuple(map(float, occupied)), tuple(map(float, signed)),
                  empty_reading(spectator(block), exposure))


def baseline_from_total(total, modes, n):
    return (modes * total - 1) / (modes * n - 2)


def locate(record, modes):
    """Infer the pair distribution without any exposure, link reading or address tag."""
    y = np.asarray(record.occupied)
    d = np.asarray(record.signed)
    if y.shape != d.shape or y.ndim != 1 or len(y) < 2:
        raise ValueError("Both records are required at every home")
    if not (np.all((0 <= y) & (y <= 1)) and np.all((0 <= d) & (d <= 1))):
        raise ValueError("Frequencies outside [0,1]")
    baseline = baseline_from_total(sum(record.occupied), modes, len(y))
    if not -1e-12 <= baseline < 0.5:
        raise ValueError("Clock population unresolved")
    baseline = max(0, baseline)
    population = 2 * modes * (y - baseline) / (1 - 2 * baseline)
    together = (population - d) / 2
    if np.min(together) < -1e-10 or together.sum() > 1 + 1e-10:
        raise ValueError("Incompatible sign and occupation records")
    return float(baseline), together


def distant_bound(record, modes, start, error):
    """Lower bound on the pair weight at remote homes under uniform frequency errors."""
    if not (0 <= error <= 1 and 0 <= start < len(record.occupied)):
        raise ValueError("Bad resolution or address")
    n = len(record.occupied)
    baseline = baseline_from_total(sum(record.occupied), modes, n)
    upper = baseline + error * modes * n / (modes * n - 2)
    if upper >= 0.5:
        return 0.0
    # For p <= 1/2 the inversion (p-b)/(1-2b) decreases with b.
    # A two-carrier block has p <= 1/2 throughout this preparation.
    return sum(max(0, modes * (p - error - upper) / (1 - 2 * upper) - (d + error) / 2)
               for p, d in zip(record.occupied[start:], record.signed[start:], strict=True))


def windows(occupied, edge, horizon, error):
    """Cover both sides of every sine-squared fringe, in conversion units."""
    lo, hi = edge
    if not (0 <= occupied <= 1 and 0 < lo <= hi and horizon > 0 and error >= 0):
        raise ValueError("Invalid clock calibration")
    lower = lo * sqrt(max(0, occupied - error))
    upper = hi * sqrt(occupied + error)
    if lower > 1 + 1e-10:
        return
    a, b = asin(min(1, lower)), asin(min(1, upper))
    for k in range(ceil(hi * horizon / pi) + 1):
        for start, stop in ((a, b), (-b, -a)):
            left = max(0, (k * pi + start) / hi - 1e-10)
            right = min(horizon, (k * pi + stop) / lo + 1e-10)
            if left <= right:
                yield Band(left, right)


def times_from_totals(active, idle, modes, size, rates, horizon, error=0.0):
    """Intersect the active average and spectator clock. Return every surviving interval."""
    own, other = rates
    own_error = error * modes * size / (modes * size - 2)
    first = windows(active, own, horizon, own_error)
    second = list(windows(idle, other, horizon, error))
    return [
        Band(max(a, x), min(b, y))
        for a, b in first for x, y in second if max(a, x) <= min(b, y)
    ]


def forecast_path(calibration, block, n, total, spectator_mean):
    """Only sums enter. The predictor cannot consult an individual home or sign."""
    modes = weights()[block][2]
    baseline = baseline_from_total(total, modes, n)
    rates = calibration.weak.spectator, calibration.colour.spectator
    own, idle = rates if block == "colour" else rates[::-1]
    stops = times_from_totals(baseline, spectator_mean, modes, n, (own, idle), 25)
    if len(stops) != 1:
        raise ValueError("No unique interval for a point comparison")
    s = (stops[0].low + stops[0].high) / 2
    recovered = Law(hop=calibration.colour.hopping.low,
                    imbalance=calibration.imbalance.low, electric=calibration.electric.low)
    pair = Pair(recovered, block, n, closed=False)
    prediction = pair.endpoints(pair.release(pair.ket(0, 0), s)).diagonal()
    minimum = eigsh(pair.h, k=1, which="SA", v0=pair.ket(0, 0).real,
                    return_eigenvectors=False, tol=1e-12)[0]
    return stops, prediction, float(2 * own.low + minimum)


def path_check():
    """Compare the predicted spatial profile with the withheld local records."""
    law = Law()
    calibration = read({r: trial(law, r, 0.20) for r in weights()})
    owners = route()
    n = len(owners)
    readings = {}
    for block, (_, _, modes) in weights().items():
        panel = observe(block, n, 20.0)
        stops, prediction, line = forecast_path(
            calibration, block, n, sum(panel.occupied), panel.spectator
        )
        _, local = locate(panel, modes)
        readings[block] = {
            "survey": panel,
            "elapsed": stops,
            "together": float(local.sum()),
            "together_from_eighth_contact": float(local[8:].sum()),
            "lower_at_0.001": distant_bound(panel, modes, 8, 0.001),
            "max_prediction_error": float(np.max(abs(prediction - local))),
            "lowest_pair_line": line,
        }
    return {"owners": owners, "readings": readings}
