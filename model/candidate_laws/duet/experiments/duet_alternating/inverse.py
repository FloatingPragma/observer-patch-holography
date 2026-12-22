"""Keep a continuous cover of the rest and moving frequencies from stops and clocks."""

import gzip
import json
from itertools import product
from math import asin, exp, log, pi, sin, sqrt

import numpy as np
from scipy.special import logsumexp, xlogy

from model.candidate_laws.duet.experiments.duet_transit import compare, walk
from . import read

BASE = read.BASE
DEPTH = 22
GUARD = 1e-5


def summary(n, active):
    # The law returns zero on every timeout. These add no likelihood factor.
    if active[n == 0].any():
        raise ValueError("A timeout was classified as charged")
    keys, idx = np.unique(n[n > 0], return_inverse=True)
    total = np.bincount(idx)
    yes = np.bincount(idx[active[n > 0]], minlength=len(keys))
    return keys.astype(float) / 2, yes, total - yes


def score(data, x, r=None):
    k, yes, no = data
    phase = np.outer(x, k)
    a = np.abs(np.sin(phase))
    b = np.abs(np.cos(phase))
    if r is not None:
        # Both absolute amplitudes are 1-Lipschitz in the argument.
        a = np.minimum(1.0, a + r * k)
        b = np.minimum(1.0, b + r * k)
    return 2 * (xlogy(yes, a) + xlogy(no, b)).sum(axis=1)


def regions(n, active):
    data = summary(n, active)
    grid = np.linspace(0, pi, 16385)
    weights = np.concatenate(
        [score(data, grid[j : j + 512]) for j in range(0, len(grid), 512)]
    )
    predicted = logsumexp(weights) - log(len(grid))
    ids = np.arange(128)
    for level in range(7, DEPTH + 1):
        radius = pi / 2 ** (level + 1)
        upper = score(data, (2 * ids + 1) * radius, radius)
        ids = ids[predicted - upper <= log(4000) + GUARD]
        if level < DEPTH:
            ids = (ids[:, None] * 2 + np.arange(2)).ravel()
    return compare.union(
        (int(i) * pi / 2**DEPTH, (int(i) + 1) * pi / 2**DEPTH) for i in ids
    )


def subtract(signal, control):
    return compare.union(
        (sqrt(max(0.0, a * a - d * d)), sqrt(b * b - c * c))
        for (a, b), (c, d) in product(signal, control)
        if b >= c
    )


def ratios(signal, reference):
    if any(a <= 0 for a, b in reference):
        return None
    return compare.union(
        (a / d, b / c) for (a, b), (c, d) in product(signal, reference)
    )


def invert(stops, counts, instrument):
    active = counts < read.M * instrument["cut"]
    count = read.measure(active, instrument)["energy"]
    raw = regions(stops, active)
    amplitude = [(sin(a / 2), sin(b / 2)) for a, b in raw]
    bands = compare.intersect(amplitude, [count])
    phases = [(2 * asin(a), 2 * asin(b)) for a, b in bands]
    p0 = exp((3 + sqrt(5) - 6) / 32)
    lo, hi = instrument["bands"][0]
    units = [(2 * p0 * a / (hi * read.C), 2 * p0 * b / (lo * read.C)) for a, b in bands]
    return dict(raw=raw, phase=phases, energy=bands, units=units)


def report():
    samples, rows = json.loads(
        gzip.decompress((BASE / "receipts.json.gz").read_bytes())
    )
    cal = list(map(read.instrument, samples))
    panels = []
    for j, row in enumerate(rows):
        stops, _, counts, *_ = read.parse(row)
        panels.append(invert(stops, counts, cal[j // 6]))
    assert len(panels) == 12
    pairs = []
    for j in (0, 6):
        for k in (2, 4):
            inferred = subtract(panels[j + k + 1]["units"], panels[j + 1]["units"])
            direct = panels[j + k]["units"]
            pairs.append(
                dict(
                    moving=inferred,
                    resting=direct,
                    common=compare.intersect(inferred, direct),
                )
            )
    scales = ratios([cal[1]["bands"][0]], [cal[0]["bands"][0]])
    groups = [ratios(panels[j + 6]["energy"], panels[j]["energy"]) for j in range(6)]
    common = scales
    for part in groups:
        if part is not None:
            common = compare.intersect(common, part)
    return dict(
        panels=panels, pairs=pairs, ratios=groups, stationary=scales, common=common
    )


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    result = report()
    walk.save_result(BASE / "inverse.json", result)
    for j, row in enumerate(result["panels"]):
        print(j, len(row["raw"]), np.round(row["units"], 6))
    print(result["pairs"], result["ratios"], result["common"])


if __name__ == "__main__":
    save()
