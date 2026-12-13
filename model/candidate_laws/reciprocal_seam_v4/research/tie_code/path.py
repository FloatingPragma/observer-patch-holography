"""Transfer ordered nine-label packets to a finite Level 202 path with a fixed companion."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
from math import isqrt

import networkx as nx

from ....reciprocal_seam.openwave.row_02.charged_recoil_grating import closed_rims
from ...source import MANIFEST
from ..strings import finite
from .study import Q, camera, patterns, prefix, source

PINS = {
    "phase-aperture": "de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020",
    "persistence-halo": "ce0d31c8f67577f74d7dadfe7180983676201466ad2c3433eeae716010045f31",
}


def path(mounted=False):
    chart, _ = source(mounted)
    rim, leg = chart["rim"], chart["leg"]
    graph = nx.Graph()
    for name, pin in PINS.items():
        raw = (camera.HERE.parents[1] / "row_04" / f"{name}.json").read_bytes()
        assert sha256(raw).hexdigest() == pin
        record = json.loads(raw)
        assert record["manifest_sha256"] == chart["manifest_sha256"]
        for i, j, rank, a, b, f in record["gateways"]:
            if rank:
                graph.add_edge(i, j, reading=(rank, a, b, f))
    free = graph.copy()
    free.remove_nodes_from(rim[1:] + [leg])
    tree = nx.dfs_tree(free, rim[0], sort_neighbors=sorted)
    route = nx.dag_longest_path(tree)[::-1] + rim[1:] + [leg]
    assert len(route) == len(set(route)) == 457
    assert (
        sha256(json.dumps(route).encode()).hexdigest()
        == "8079d49b8c0a03eec85fe3117989fe2032f47bc8dccf343362db5430b13abdb1"
    )
    assert all(graph.has_edge(i, j) for i, j in pairwise(route))
    if mounted:
        check = closed_rims.enroll(
            MANIFEST.parent.parent / "level202-r7904", list(pairwise(route))
        )
        edges = check["oriented_gates_owner_peer_slots_rank_receipts_flux"]
        for i, j, _, _, rank, a, b, f in edges:
            expected = (rank, a, b, f) if i < j else (rank, b, a, -f)
            assert graph[i][j]["reading"] == expected
    return route[:-1], leg


def span(limit):
    """Exact n=9, K=π relative law. Store a+b/√82 for current tag parity 0.
    The other parity is its algebraic conjugate at each transfer.
    """
    prev = [(F(0), F(0))] * (limit + 1)
    prev[1] = F(1, 2), F(1, 2)
    for j in range(1, 9):
        d = j * (9 - j)
        c, t = F(2 * d, 81), F(4 * d * d, 81 * 82)
        rho = 1 - 2 * c + t
        out = [(F(0), F(0))] * (limit + 1)
        for s in range(2, limit + 1):
            a, b = prev[s - 1]
            x, y = prev[s - 2]
            u, v = out[s - 2]
            out[s] = (
                c * (a - b / 82) + (c - t) * x + c * y / 82 + rho * u,
                c * (a - b) + (c - t) * y + c * x + rho * v,
            )
        prev = out
    return [2 * a for a, _ in prev]


def upper_root(x):
    n = 10**12
    return F(1 + isqrt(x.numerator * n * n // x.denominator), n)


def witness(cells=100, length=80):
    """Conservative independent proof. No evaluation of a full transfer matrix."""
    lost = 1 - sum(span(length))
    assert 0 < lost < 1
    theta = F(3141593, 10**6 * (cells + 1))  # π/(M+1) rounded up
    price = (
        F(4, 9) + F(725, 9) * lost / (1 - lost) + 3 * upper_root(F(2)) * theta**2 / 2
    )
    y = 1 - theta / 2
    floor = 8 * y / (9 + upper_root(81 - 16 * y))
    return dict(
        length=2 * cells + length - 1,
        lost=lost,
        price_max=price,
        floor_min=floor,
        fraction_min=weight(floor - price),
    )


def weight(margin):
    """Upper bound the largest difference of the split and all-tag floors."""
    gap = 8 / (9 + F(isqrt(65 * 10**24), 10**12)) - F(4, 9)
    return margin / gap


def budget(size, p):
    """Sharp common local capacities if all placements are admitted."""
    peaks = [max(prefix(w)[j] ** 2 for w in patterns(p)) for j in range(10)]
    return tuple(
        max(peaks[max(0, r + 9 - size) : min(9, r) + 1]) for r in range(1, size)
    )


def radial(sites, p, uniform=False):
    """Mean calibrated cut charges in the supplied path ruler, conditional on loads."""
    if len(sites) != 9 or any(b <= a for a, b in pairwise(sites)):
        raise ValueError("Need nine ordered occupied sites")
    dist = [abs(j - sites[4]) for j in sites]
    words = patterns(p)
    q = [F(sum(Q[w[j]] * v * v for w, v in words.items()), 3 * 162) for j in range(9)]
    if uniform:
        q = [sum(q) / 9] * 9
    return dict(
        center=q[4],
        inside=sum(a for a, d in zip(q, dist, strict=True) if d <= 1),
        total=sum(q),
        moment=sum(a * d * d for a, d in zip(q, dist, strict=True)),
    )


def aperture():
    """Occupancy average of the three-seat charge comparison at launch on 96 seats."""
    w = finite.tables(9, 96)
    left, right = finite.norms(w, 9)

    def adjacent(i):
        both = sum(
            left[x][i]
            * finite.square(w[x][i][1])
            * finite.square(w[x + 1][i + 1][1])
            * right[x + 2][i + 2]
            for x in range(len(w) - 1)
        )
        return F(both, left[-1][9])

    # The centre and any immediately adjacent stocks are in the middle triple.
    return (1 + adjacent(3) + adjacent(4)) / 9


def drift(conjugate=False):
    """Mean displacement of each occupied rank after the first disjoint layer."""
    w = finite.tables(9, 96)
    left, right = finite.norms(w, 9)
    sign = -1 if conjugate else 1
    result = []
    for j in range(9):
        numerator = 0
        for x in range(0, 96, 2):
            # A for 10, B for 01. The right output is (iA+B)/(1+i).
            a, b = finite.mul(w[x][j][1], w[x + 1][j + 1][0])
            c, d = finite.mul(w[x][j][0], w[x + 1][j][1])
            outside = left[x][j] * right[x + 2][j + 1]
            numerator += outside * (
                (c - sign * b) ** 2 + (d + sign * a) ** 2 - 2 * (c * c + d * d)
            )
        result.append(F(numerator, 2 * left[-1][9]))
    return result


def windows(route):
    q, z, _ = finite.readings(finite.tables(9, 96), 9)
    floor = finite.split_lower(9, z)
    short = dict(length=96, price=q, floor_min=floor, fraction_min=weight(floor - q))
    for start, data in [(180, short), (88, witness())]:
        stop = start + data["length"] - 1
        layers = min(start, len(route) - 1 - stop) - 2
        assert start % 2 == layers % 2 == 0 and layers > 0
        yield dict(
            start=start,
            end=stop,
            first=route[start],
            last=route[stop],
            layers=layers,
            **{k: float(x) for k, x in data.items()},
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    route, leg = path(parser.parse_args().mounted)
    print("endpoints and companion", route[0], route[-1], leg)
    print("96-seat neutral mean at radius one", float(aperture()))
    print("fifth rank, first layer", float(drift()[4]), float(drift(True)[4]))
    for data in windows(route):
        print(data)
    for p in (0, 1):
        c = budget(len(route), p)
        print(
            ("N", "P")[p], "link maximum and sum", max(c), sum(c), radial(range(9), p)
        )
