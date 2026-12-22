"""An angle-free range for the two silent contacts and exact finite controls."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...radar import support
from . import circuit

FILE = Path(__file__).with_name("controls.json")
PAIRS = list(combinations(range(30), 2))
ROUTE = (25, 23, 24, 15, 11, 12)


def panel():
    source, _, _, response, _ = support.histories()
    lag = support.first(response, 1e-8) - 1
    for tol in (1e-10, 1e-6):
        np.testing.assert_array_equal(lag, support.first(response, tol) - 1)
    bins = {
        (a, b): int(k)
        for a, row in zip(support.EDGES, lag, strict=True)
        for b, k in enumerate(row)
        if k > 0
    }
    if len(bins) != 600 or {(12, 24), (24, 12)}.intersection(bins):
        raise ValueError("unexpected calibration")
    return source, bins


def verify(bins, control, strict):
    """Integer inequalities for all stations, every positive calibration bin and path."""
    den = control["denominator"]
    costs = control["distances"]
    delays = control["delays"]
    if not all(type(x) is int for x in [den, *costs, *delays]) or len(delays) != 30:
        raise ValueError("integer control expected")
    if den <= 0 or min(costs) < int(strict) or min(delays) < 0:
        raise ValueError("positivity")
    distance = [[0] * 30 for _ in range(30)]
    for (i, j), x in zip(PAIRS, costs, strict=True):
        distance[i][j] = distance[j][i] = x
    for i, j in PAIRS:
        if any(distance[i][j] > distance[i][k] + distance[k][j] for k in range(30)):
            raise ValueError("triangle")
    for (i, j), k in bins.items():
        d = distance[i][j] + delays[i] + delays[j]
        if not (k - 1) * den + int(strict) <= d <= k * den:
            raise ValueError("visibility bin")
    times = [distance[i][j] for i, j in zip(ROUTE, ROUTE[1:])]
    if sum(times) > den - int(strict):
        raise ValueError("time budget")
    return dict(
        denominator=den, legs=times, elapsed=sum(times), across=distance[24][12]
    )


def report():
    source, bins = panel()
    witness = json.loads(Path(__file__).with_name("circuit.json").read_bytes())
    if (
        source != witness["distance"]["receipt"]
        or list(ROUTE) != witness["distance"]["seam_route"]
    ):
        raise ValueError("wrong contacts")
    grid = [[bins[i, j] for j in (20, 28)] for i in (12, 24)]
    if grid != [[2, 3], [3, 1]]:
        raise ValueError("changed bins")
    controls = json.loads(FILE.read_bytes())
    checks = {}
    for key, num, den in (("lower", 1, 2), ("upper", 1, 1), ("interior", 7, 10)):
        r = verify(bins, controls[key], key == "interior")
        if r["across"] * den != r["denominator"] * num:
            raise ValueError("wrong target value")
        checks[key] = r
    return dict(
        receipt=source["receipt"],
        controls=circuit.packet.digest(FILE),
        senders=[12, 24],
        receivers=[20, 28],
        lags=grid,
        visible=len(bins),
        limits=checks,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
