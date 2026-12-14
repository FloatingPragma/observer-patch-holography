"""Independent beacon angles and clock intervals, then reciprocal radar on a held pair."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import asin, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix

from . import front_current as fc
from ..row_26 import cap_mix

OUT = Path(__file__).with_suffix(".json")
CENTRE = fc.CENTRE
SITES = [CENTRE, 115, 45, 47, 40, 7]
D = 64
THRESHOLD = 1.0e-5


def train(lap, area, i):
    """Two independent labelled launches without any mirror or reset."""
    a, b = np.array([[-1, -1, 1, 1], [-1, 1, -1, 1]])
    q = np.zeros((len(area), 4))
    p = q.copy()
    shots = []
    for n in range(D + 2):
        if n in (0, D):
            sign = a if n == 0 else b
            q[i] += 0.1 * sign
        p -= lap @ q / 3
        q += p / (3 * area[:, None])
        if n in (0, D):
            x = (q[fc.RING] - q[CENTRE]) @ sign / 0.4
            shots.append([x, p[CENTRE] @ sign / 0.4])
        if n in (1, D + 1):
            shots[-1].append(p[CENTRE] @ sign / 0.4)
    return shots


def radar(lap, area, i, j):
    """Each sender times its own return. Mirror sees no preset trigger."""
    p = np.zeros((len(area), 4))
    q = np.zeros_like(p)
    q[i] = [0.1, -0.1, 0.1, -0.1]
    for t in range(1, 7):
        p -= lap @ q / 3
        q += p / (3 * area[:, None])
        q[j, :2] += p[j, :2]
        response = p[i] @ np.array([5, -5, -5, 5])
        if abs(response) > THRESHOLD:
            return t, response
        assert abs(response) < 1e-12
    raise ValueError("no return")


def leading(g, area, a, b):
    """Exact coefficient of the earliest flux at b from a potential impulse on a."""
    paths = list(nx.all_shortest_paths(g, a, b))
    d = len(paths[0]) - 1
    total = F(0)
    for path in paths:
        x = F(1, 3 ** (2 * d - 1))
        for u, v in zip(path[:-1], path[1:], strict=True):
            x *= g[u][v]["w"]
        for u in path[1:-1]:
            x /= area[u]
        total += x
    return d, total


def predictions(degrees):
    # Two independent 3..4 central-time brackets. Max occurs at a corner.
    h = degrees * pi / 360
    lower = 6 * sin(h - 0.000073)
    upper = max(8 * sin(h + 0.000073), sqrt(1 + 48 * sin(h + 0.000073) ** 2))
    rate = (D + 1) / (D - 1)
    assert upper < 9 / rate
    return [n for n in [2, 4, 6, 8] if (n - 1) / rate < upper and n * rate > lower]


def read():
    src, g, *_ = cap_mix.chart_data()
    chart, _, _, source = fc.echo.sphere_input.build(False)
    raw = fc.OUT.read_bytes()
    base = json.loads(raw)
    assert src == source == base["source"]
    c = csr_matrix(g["curl"])
    lap = (c.T @ c).tocsr()
    k = fc.graph(chart, 1)
    net = nx.Graph()
    for i, neighbours in enumerate(k):
        for j, v in neighbours.items():
            net.add_edge(i, j, w=v)
    angles = {}
    beacons = []
    for i in SITES[1:]:
        original = [
            r["current_degrees"]
            for r in base["rows"]
            if r["mirror"] == i and r["w"] == "1"
        ][0]
        d, tap = leading(net, chart.areas, i, CENTRE)
        assert d == 2
        spokes = [F(k[i].get(j, 0), 9) for j in fc.RING]
        angles[i] = fc.angle([a * a for a in spokes])
        assert angles[i] == original
        for x, first, second in train(lap, g["area"], i):
            np.testing.assert_allclose(x, np.array(spokes, float), rtol=0, atol=1e-12)
            assert abs(first) < 1e-12 and abs(second - float(tap)) < 1e-12
        beacons.append(
            dict(
                face=i,
                owner=fc.OWNERS[i],
                unit_spokes=[str(a) for a in spokes],
                degrees=angles[i],
                central_contrast=str(tap),
                interval_counts=D,
            )
        )
    pairs = []
    for a, b in combinations(SITES, 2):
        sep = None if a == CENTRE else abs(angles[a] - angles[b])
        permitted = None if sep is None else predictions(sep)
        dist, tap = leading(net, chart.areas, a, b)
        for i, j in [(a, b), (b, a)]:
            t, receipt = radar(lap, g["area"], i, j)
            assert t == 2 * dist and abs(receipt - float(tap * tap)) < 1e-12
        pairs.append(
            dict(
                ports=[a, b],
                separation=sep,
                permitted=permitted,
                both_counts=t,
                unit_contrast=str(tap * tap),
            )
        )
    return dict(
        source=src,
        front_current_sha256=sha256(raw).hexdigest(),
        centre=[346, CENTRE],
        ring=fc.RING,
        beacons=beacons,
        pairs=pairs,
    )


def test_centre_beacons():
    x = read()
    assert x == json.loads(OUT.read_bytes())
    err = 2e-6
    assert min(float(F(row["unit_contrast"])) for row in x["pairs"]) > THRESHOLD + err
    # At most two illuminated spokes with value 1/9, minimum resultant 1/81.
    assert asin(81 * (4 * err / 9 + 6 * err**2)) < 0.000073
    assert [predictions(x) for x in (30, 60, 90, 120)] == [[2], [4], [6], [6, 8]]
    failed = []
    for row in x["pairs"]:
        a, b = row["ports"]
        n = row["both_counts"]
        if a == CENTRE:
            assert n == 4
            continue
        if n not in row["permitted"]:
            failed.append((a, b))
        if b != 7:
            trial = 2 * (11 / 3) * sin(row["separation"] * pi / 360)
            assert n - 1 < trial <= n
            assert row["permitted"] == [n]
    assert failed == [(45, 7), (47, 7)]


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
