"""Relative phase and finite spectral bounds with one lower and two colours."""

import json
from itertools import pairwise
from math import asin, sqrt, tan
from pathlib import Path

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ...research.strings.study import amplitude
from ..row_30 import waves

EDGES = tuple(pairwise(waves.PATH))

OUT = Path(__file__).with_suffix(".json")
Z = np.array([1, 1j, -1, -1j])
EPS = 1e-5
TIGHT_RATE = 4e-8
ANGLE = 0.00025


def apparatus():
    links = waves.wiring(False)
    edges = sorted(EDGES, key=links.__getitem__)
    labels = dict.fromkeys(waves.PATH, 1) | dict(
        zip(waves.PATH[:3], (5, 2, 3), strict=True)
    )
    s = Sector(edges, labels, [-2] * 9)
    assert [{edges[k] for k in layer} for layer in s.layers] == [
        set(EDGES[i::2]) for i in range(2)
    ]
    assert np.all(np.abs(s.fluxes) == 2)
    pos = np.array(
        [[waves.PATH.index(s.owners[w.index(k)]) for k in (5, 2, 3)] for w in s.words]
    )
    # Park two lowers off the guide. Fix exterior by tree summation.
    g = nx.Graph(sorted(links))
    g.remove_edges_from(EDGES)
    demand = (
        dict.fromkeys(g, 0)
        | {1: -3, 2: -3}
        | dict(zip(s.owners, s.exterior, strict=True))
    )
    ext = []
    for a, b in reversed(list(nx.bfs_edges(g, 0, sort_neighbors=sorted))):
        if demand[b]:
            ext.append([b, a, demand[b]])
            demand[a] += demand[b]
            demand[b] = 0
    assert not any(demand.values())
    return s, pos, ext


def packet(pos, n, K):
    d = tan(K / 2)
    t = 0.5 - 0.5 * (n * n + 1) * d / (n + sqrt(n * n + (n * n + 1) * d * d))
    x = np.array([amplitude(sorted(p[:n]), t) for p in pos])
    return x / np.linalg.norm(x)


def advance(s, x):
    """Remove only the same electric phase from every word."""
    for layer in s.layers:
        for i in layer:
            x = (1 - 1j) / 2 * x + (1 + 1j) / 2 * x[s.swaps[i]]
    return x


def read(s, pos, a, b, tag):
    x = a[:, None] + b[:, None] * Z
    weights = np.sum(abs(x) ** 2, axis=0)
    x = x / np.sqrt(weights)
    masks = [(pos == np.arange(i, i + 3)).all(axis=1) for i in (4, 6)]
    masks.append(pos[:, 0] < pos[:, tag])
    rates = []
    for j in range(3):
        if j:
            x = advance(s, x)
        rates.append([np.sum(abs(x[m]) ** 2, axis=0) for m in masks])
    return dict(norm2=weights.tolist(), rates=np.array(rates).tolist())


def decode(row):
    r = np.array(row["rates"]) * row["norm2"]
    cross = r @ Z.conj() / 4
    c0, c1, _ = cross[:, 0]
    held = (r[0, 0].mean() + 2 * (Z * c1 * c1 / c0).real) / row["norm2"]
    d = abs(cross[1, 2] - cross[0, 2])
    floor = max(0, d - 4 * EPS)
    return dict(
        phase=float(np.angle(c1 / c0)),
        pitch=float(np.angle(cross[0, 1] / c0)),
        min_cross=float(min(abs(c0), abs(c1))),
        forecast=held.tolist(),
        order_change=float(d),
        rms_floor=sqrt(2) * floor,
        support_floor=4 * asin(floor / 2),
    )


def predict_third(x, y, error=ANGLE):
    """Use only the first two moving increments, allowing separate energy zeros."""
    assert x - error > y + error and 2 * (y - error) > x + error

    def fit(a, b):
        mass = (a * a - b * b) / (2 * (2 * b - a))
        h = b * b + 4 * mass * b
        return mass, h / (sqrt(9 * mass**2 + h) + 3 * mass)

    low, upper = fit(x - error, y + error)
    high, lower = fit(x + error, y - error)
    return dict(mass=[low, high], third=[lower, upper])


def report():
    s, pos, ext = apparatus()
    rest = [packet(pos, n, 0) for n in (1, 2, 3)]
    rows = {}
    for n in (1, 2, 3):
        a = rest[n - 1]
        if n < 3:
            rows[f"{n}{n + 1}"] = read(s, pos, a, rest[n], n)
        for K in (-1, 1, -3, 3):
            rows[f"{n}@{K:+d}"] = read(s, pos, a, packet(pos, n, K), min(2, n))
    for row in rows.values():
        row.update(decode(row))
    return dict(
        manifest_sha256=json.loads(
            Path(waves.__file__).with_suffix(".json").read_text()
        )["manifest_sha256"],
        path=waves.PATH,
        exterior=ext,
        epsilon=EPS,
        rows=rows,
        second_difference=rows["12"]["phase"] - rows["23"]["phase"],
        independent_offsets=dict(
            rate_error=TIGHT_RATE,
            phase_error=ANGLE,
            predictions={
                str(K): predict_third(*(rows[f"{n}@{K:+d}"]["phase"] for n in (1, 2)))
                for K in (-1, 1, -3, 3)
            },
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
