"""Keep the charged partner, the coherent link readings and every non-leaf contact."""

import argparse
from itertools import pairwise
import json
from math import sqrt
from pathlib import Path

import networkx as nx
import numpy as np

from ...runner import check
from ..work.rule import exchange
from .study import LAUNCHES, PATH, PINS, chart

OUT = Path(__file__).with_name("charged.json")
FIXED = (12, 19, 45)
ARMS = ((12, 16, 0), (19, 17, 29, 31, 28, 18, 1, 3, 0), (45, 65, 67, 66, 25, 1, 3, 0))
STOPS = 4


def apparatus(mounted=False):
    g, order = chart(mounted)
    assert tuple(sorted(i for i in g if g.degree(i) == 1)) == FIXED
    assert all(nx.is_path(g, p) for p in ARMS)
    g.remove_nodes_from(FIXED)
    edges = [(i, j) for _, i, j in order if i in g and j in g]
    assert len(edges) == 102 and nx.is_connected(g)
    slot = {}
    for k, (i, j) in enumerate(edges):
        slot[i, j] = k, 1
        slot[j, i] = k, -1
    # Encode f as a byte offset from 32.
    home = np.full(len(edges), 32, np.uint8)
    for arm in ARMS:
        for i, j in pairwise(arm[1:]):
            k, s = slot[i, j]
            home[k] = int(home[k]) + s
    paths = {}
    for i in sorted(g):
        for j in sorted(g):
            if i >= j:
                continue
            if i in PATH and j in PATH:
                a, b = sorted((PATH.index(i), PATH.index(j)))
                p = PATH[a : b + 1]
                if p[0] != i:
                    p = p[::-1]
            else:
                p = min(nx.all_shortest_paths(g, i, j))
            assert len(p) - 1 == nx.shortest_path_length(g, i, j)
            paths[i, j] = [slot[e] for e in pairwise(p)]
            paths[j, i] = [(k, -s) for k, s in paths[i, j][::-1]]
    return sorted(g), edges, home.tobytes(), paths


def transfer(f, route):
    b = bytearray(f)
    for k, s in route:
        b[k] += 3 * s
    return bytes(b)


def launch(home, paths):
    # key (lower address, signed link word), row indexed by neutral holder
    v = {}
    for t, weights in enumerate(LAUNCHES.values()):
        norm = sqrt(2 * sum(abs(x) ** 2 for x in weights.values()))
        for (x, y), amp in weights.items():
            for i, j, sign in ((x, y, -1), (y, x, 1)):
                c, u = PATH[i], PATH[j]
                f = transfer(home, paths[0, c] if c else [])
                block = v.setdefault((c, f), np.zeros((80, len(LAUNCHES)), complex))
                block[u, t] += sign * amp / norm
    return v


def visit(v, i, j, k, cap, reverse=False):
    # For a fixed link word rotate the neutral only when the lower is elsewhere.
    b = (1 - 1j if reverse else 1 + 1j) / 2
    pairs = set()
    for (c, f), arr in v.items():
        if c not in (i, j):
            d = b * (arr[j] - arr[i])
            arr[i] += d
            arr[j] -= d
            continue
        # Name every two-column block by its left incoming word.
        left = f if c == i else transfer(f, [(k, -1)])
        pairs.add(left)
    for left in pairs:
        x = left[k] - 32
        if max(x * x, (x + 3) ** 2) > cap:
            continue
        assert exchange(5, 0, x, cap - x * x).term.flux == x + 3
        right = transfer(left, [(k, 1)])
        p = v.setdefault((i, left), np.zeros((80, len(LAUNCHES)), complex))
        q = v.setdefault((j, right), np.zeros_like(p))
        d = b * (q - p)
        d[[i, j]] = 0  # Both occupied endpoints are fixed.
        p += d
        q -= d


def read(v, paths):
    close = np.zeros((3, len(LAUNCHES)))
    sign = np.zeros_like(close)
    for (c, f), arr in v.items():
        for u in np.flatnonzero(np.any(arr != 0, axis=1)).tolist():
            route = paths[c, u]
            mask = np.array([True, len(route) <= 4, len(route) <= 6])[:, None]
            close += mask * abs(arr[u]) ** 2
            target = v.get((u, transfer(f, route)))
            if target is not None:
                sign += mask * (target[c].conj() * arr[u]).real
    assert np.max(abs(close[0] - 1)) < 1e-12
    odd = (close - sign) / 2

    def row(vals):
        return [round(float(x), 12) for x in vals]

    return dict(
        within_four=row(close[1]),
        within_six=row(close[2]),
        odd=row(odd[0]),
        odd_and_within_four=row(odd[1]),
    )


def run(mounted=False):
    nodes, edges, home, paths = apparatus(mounted)
    records = {}
    for cap in (9, 225):
        v = launch(home, paths)
        rows = [read(v, paths)]
        for _ in range(STOPS):
            for k, (i, j) in enumerate(edges):
                visit(v, i, j, k, cap)
            rows.append(read(v, paths))
        records[str(cap)] = rows
    return dict(
        level=1,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        arms=[list(a) for a in ARMS],
        active=len(nodes),
        bonds=len(edges),
        order=list(LAUNCHES),
        passes=list(range(STOPS + 1)),
        records=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    data = run(opt.mounted)
    if opt.write:
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    check(data, json.loads(OUT.read_text()))
    for cap, rows in data["records"].items():
        print(cap, rows[0], rows[-1])
