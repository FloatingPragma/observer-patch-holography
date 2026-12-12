"""Two zero-mean normal profiles and a phase-space test of the area detector."""

from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_source.front import (
    read as front,
)

HERE = Path(__file__).resolve().parent
loop = front.loop
ANCHORS = (3, 70)
RIM = 1


def mean_sum(c, f):
    return sum(a * x for a, x in zip(c.areas, f, strict=True))


def drive(c, f):
    """Signed seam differences of a face profile."""
    return [a * f[u] + b * f[v] for (u, a), (v, b) in c.sides]


def decode(c, edges):
    """Recover a field up to a constant, then fix the zero-weighted-mean reference."""
    values = {0: Q(0)}
    todo = [0]
    while todo:
        u = todo.pop()
        for e in c.curl[u]:
            (i, a), (j, b) = c.sides[e]
            v, s = (j, a) if i == u else (i, b)
            if v not in values:
                values[v] = values[u] - s * edges[e]
                todo.append(v)
    f = [values[i] for i in range(c.faces)]
    assert drive(c, f) == edges
    bias = mean_sum(c, f) / sum(c.areas)
    return [v - bias for v in f]


def profiles(c):
    graph = nx.Graph((i, j) for (i, _), (j, _) in c.sides if i != j)
    dist = [nx.single_source_shortest_path_length(graph, i) for i in ANCHORS]
    assert dist[0][ANCHORS[1]] == 7
    for n, anchor in enumerate(ANCHORS):
        p = [Q((dist[0][j] <= 3) == bool(n)) for j in range(c.faces)]
        spare = min(i for i, d in dist[n].items() if d == 2 and c.areas[i] == 1)
        f = p.copy()
        f[anchor] -= mean_sum(c, p) / c.areas[anchor]
        g = [Q(dist[n][j] > 1) for j in range(c.faces)]
        g[spare] -= mean_sum(c, g) / c.areas[spare]
        assert mean_sum(c, f) == mean_sum(c, g) == 0
        # This verifies exact localization for *every* nearest-neighbour operator.
        for i in graph:
            for j in (i, *graph[i]):
                assert g[i] * f[j] == p[j]
        yield anchor, spare, f, g


def move(c, e, b):
    """One registered field step. B is the magnetic density, not flux."""
    b = [
        v - loop.dot(col, e) / (3 * a)
        for v, a, col in zip(b, c.areas, c.curl, strict=True)
    ]
    return [x + y / 3 for x, y in zip(e, drive(c, b), strict=True)], b


def signal(c, e, b, last):
    """Integer replay of the staggered step, read on a single rim."""
    factor = lcm(*(x.denominator for x in e + b))
    e = [int(x * factor) for x in e]
    b = [int(x * factor) for x in b]
    step = 3 * lcm(*((3 * a).numerator for a in c.areas))
    coeff = [int(step / (3 * a)) for a in c.areas]
    assert all(
        x % 3 == 0 and 3 * x * a == step for x, a in zip(coeff, c.areas, strict=True)
    )
    out = []
    for t in range(last + 1):
        out.append(Q(loop.dot(c.curl[RIM], e), factor))
        if t == last:
            break
        b = [
            step * v - x * loop.dot(col, e)
            for v, x, col in zip(b, coeff, c.curl, strict=True)
        ]
        e = [step * x + y // 3 for x, y in zip(e, drive(c, b), strict=True)]
        factor *= step
    return out


def trial(c, f, g, base):
    # The same pooled electric readout recovers the two nonzero commands.
    e = drive(c, g)
    blank = [Q(0)] * c.faces
    first, _ = move(c, e, f)
    other, _ = move(c, e, blank)
    observed = [3 * (x - y) for x, y in zip(first, other, strict=True)]
    assert any(observed) and any(e)
    assert decode(c, e) == g and decode(c, observed) == f
    assert drive(c, [x + 1 for x in g]) == e
    reads = []
    for u, v in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        initial = [v * x for x in e]
        mag = [u * x for x in f]
        signal0 = signal(c, initial, mag, len(base) - 1)
        check, _ = move(c, initial, mag)
        assert signal0[1] == loop.dot(c.curl[RIM], check)
        for i, x in c.curl[RIM].items():
            initial[i] += x
        signal1 = signal(c, initial, mag, len(base) - 1)
        diff = [x - y for x, y in zip(signal1, signal0, strict=True)]
        assert diff == base
        reads.append(
            dict(
                signs=[u, v],
                parked_sha256=front.digest(signal0),
                difference_sha256=front.digest(diff),
            )
        )
    assert len({r["parked_sha256"] for r in reads}) == 4
    return dict(
        electric_nonzero=sum(x != 0 for x in e),
        magnetic_nonzero=sum(x != 0 for x in observed),
        comparisons=reads,
    )


def record():
    c, release, archive = front.chart()
    p = loop.polynomial(c.curl, c.areas, len(c.seams))
    base = [
        x for (x,) in loop.readbacks(c.curl, c.areas, {RIM: 1}, [RIM], 2 * (len(p) - 1))
    ]
    J = loop.check(base, p)
    assert c.areas[RIM] == 1
    W = 1 / (1 - J)
    assert W == sum(c.areas)
    rows = []
    for anchor, spare, f, g in profiles(c):
        rows.append(
            dict(
                anchor=anchor,
                spare=spare,
                f_anchor=str(f[anchor]),
                g_spare=str(g[spare]),
                **trial(c, f, g, base),
            )
        )
    return dict(
        release=release,
        manifest_sha256=loop.MANIFEST,
        archive_sha256=archive,
        reference=0,
        probe_rim=RIM,
        samples=len(base),
        inverse=str(J),
        chart_weight=str(W),
        profiles=rows,
        mixed_differences=[0, 0],
        physical_null_displacements_established=False,
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
