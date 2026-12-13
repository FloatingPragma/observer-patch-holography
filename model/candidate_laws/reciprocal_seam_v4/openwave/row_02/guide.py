"""Weigh a sharp lower by return counts on the measured Level 202 guide."""

from itertools import product
from math import acos, asin, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ...research.free_records.box import cli
from ..slice202 import guide as slice_guide
from ..slice202 import guide_alias
from .pair import TRIALS, mean, sample

SEED = 1395211024
EARLY = (1, 2, 3, 7, 11, 22)
LATE = tuple(range(16, 22))
# Simultaneous 99% coverage for at most 64 binary frequencies.
RADIUS = sqrt(log(128 / 0.01) / (2 * TRIALS)) + 1e-10
CENTRE = guide_alias.START
MOUNT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam v4")
    / "20261213-v4-r13952-01/observations/level202-r13952"
)


def sweep(v, layers, slope, origin, rate=RATE):
    """Direct v4 propagation. Drop only the electric price at the origin."""
    h = np.array([[rate, -rate], [-rate, rate + slope]])
    gate = expm(-1j * h)
    phase = np.exp(-1j * slope * (np.arange(len(v)) - origin))
    for j in layers:
        a, b = v[j], v[j + 1]
        v *= phase
        v[j] = phase[j] * (gate[0, 0]*a + gate[0, 1]*b)
        v[j + 1] = phase[j] * (gate[1, 0]*a + gate[1, 1]*b)


def returns(layers, size, origin, slope, stops, impulse=0.0, rate=RATE):
    v = np.zeros(size, complex)
    v[origin] = 1
    pulse = np.exp(1j * impulse * (np.arange(size) - origin))
    rows = []
    for n in range(1, max(stops) + 1):
        sweep(v, layers, slope, origin, rate)
        if n in stops:
            assert abs(np.vdot(v, v) - 1) < 1e-11
            rows.append(float(abs(v[origin])**2))
        v *= pulse
    return rows


def alternate(p, tilt, stops):
    """Forecast from only the crossing probability and phase step."""
    radius = 2 * max(stops) + 2
    x = np.arange(-radius, radius + 1)
    v = np.zeros(len(x), complex)
    v[radius] = 1
    c, s = sqrt(1 - p), 1j * sqrt(p)
    rows = []
    for n in range(1, max(stops) + 1):
        for parity in (0, 1):
            j = np.arange(parity, len(x) - 1, 2)
            v[j], v[j+1] = c*v[j] + s*v[j+1], s*v[j] + c*v[j+1]
        v *= np.exp(-1j * tilt * x)
        if n in stops:
            rows.append(float(abs(v[radius])**2))
    return rows


def inertia(x):
    return 2 * sqrt((1 + x) / (1 - x))


def bounds(row):
    y = mean(row, (1, 0))
    if not RADIUS < y < 1 - RADIUS:
        raise ValueError("Unresolved return or loss")
    return y - RADIUS, y + RADIUS


def branches(first, second):
    """Both signs of the second return amplitude. Reduce tilt to [0, pi]."""
    a, b = bounds(first)
    lo, hi = 1 - sqrt(b), 1 - sqrt(a)
    alpha = [asin(sqrt(p)) for p in (lo, hi)]
    line = dict(
        crossing=[lo, hi],
        inertia=[inertia(1 - 2*hi), inertia(1 - 2*lo)],
    )
    den = [2*p*(1-p) for p in (lo, hi)]
    if lo <= 0.5 <= hi:
        den.append(0.5)
    for sign in (-1, 1):
        cosines = [(r - sign*sqrt(t))/d for r, t, d in product((a, b), bounds(second), den)]
        if min(cosines) > 1 or max(cosines) < -1:
            continue
        limits = [acos(max(-1, min(1, c))) for c in (max(cosines), min(cosines))]
        pred = alternate((lo + hi)/2, sum(limits)/2, EARLY[2:])
        forecast = []
        for n, y in zip(EARLY[2:], pred, strict=True):
            # Two rotations per sweep. Previous pulses act on |x| <= 2j.
            error = 2*n*(alpha[1]-alpha[0]) + n*(n-1)*(limits[1]-limits[0])/2
            forecast.append([max(0.0, y-error-1e-10), min(1.0, y+error+1e-10)])
        yield dict(**line, second_sign=sign, tilt=limits, forecast=forecast)


def compatible(interval, row):
    a, b = bounds(row)
    return a <= interval[1] and interval[0] <= b


def early(rows):
    if len(rows) != len(EARLY):
        raise ValueError("Missing native stop")
    options = list(branches(*rows[:2]))
    for opt in options:
        opt["matches"] = [
            compatible(i, r) for i, r in zip(opt["forecast"], rows[2:], strict=True)
        ]
    return options


def late(rows):
    """Use only the six binary return banks. Enumerate unresolved signs."""
    if len(rows) != len(LATE):
        raise ValueError("Missing impulse stop")
    magnitudes = [[sqrt(x) for x in bounds(row)] for row in rows]
    solutions = []
    for signs in product((-1, 1), repeat=len(rows)-1):
        amps = [[z*t for t in pair] for z, pair in zip((1, *signs), magnitudes, strict=True)]
        low, high = -1, 1
        for j, n in enumerate(LATE[1:-1], 1):
            values = [
                (1 + ((n-1)*(2*n+1)*left + (n+1)*(2*n-1)*right)/mid) / (4*n*n - 1)
                for left, mid, right in product(*amps[j-1:j+2])
            ]
            low, high = max(low, min(values)-1e-12), min(high, max(values)+1e-12)
        if low <= high:
            if low <= -1 or high >= 1:
                raise ValueError("Unbounded inertia")
            solutions.append(dict(signs=[1, *signs], inertia=[inertia(low), inertia(high)]))
    return solutions


def read(mounted=False, *, archive=MOUNT):
    data, _, plan, _ = guide_alias.setup()
    if mounted and slice_guide.read(Path(archive)) != data:
        raise ValueError("Mounted Level 202 guide differs from the deposited selection")
    sites = data["source_offsets"]
    layers = [np.asarray(layer) for layer in plan]
    assert 2*max(EARLY + LATE) < min(CENTRE, len(sites) - CENTRE - 1)
    rng = np.random.default_rng(SEED)

    def counts(probabilities):
        rounded = [round(y, 10) for y in probabilities]
        return [sample(rng, (y, 1-y)) for y in rounded]

    panels = {}
    for background in (0, -1):
        slope = (6*background + 9) / PHASE_DENOMINATOR
        args = layers, len(sites), CENTRE, slope
        impulse = len(layers)*slope
        raw = counts(returns(*args, EARLY))
        cancelled = counts(returns(*args, LATE, impulse))
        panels[str(background)] = dict(
            impulse=impulse,
            native=raw, first_two=early(raw),
            compensated=cancelled, late_solutions=late(cancelled),
            half_rate=returns(*args, EARLY, rate=RATE/2),
            omitted_pulse=returns(*args, LATE),
        )
    return dict(
        release="20261203-electric-seams-v1", run="level202-r13952",
        manifest_sha256=data["manifest_sha256"], guide_sha256=guide_alias.GUIDE_SHA,
        origin=sites[CENTRE], index=CENTRE, endpoints=[sites[0], sites[-1]],
        counts_per_sweep=len(layers), native_stops=list(EARLY), pulse_stops=list(LATE),
        trials=TRIALS, seed=SEED, probability_radius=RADIUS, panels=panels,
        electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
