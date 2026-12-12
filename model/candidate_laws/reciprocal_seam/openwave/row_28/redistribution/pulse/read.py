"""Recover the three flux responses from squared readings on one-seam trials."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import ceil, floor, lcm
from pathlib import Path

import networkx as nx
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution import (
    read as group,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective import (
    pilot,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.integral_area import (
    read as gap,
)

HERE = Path(__file__).resolve().parent
PROBES = (0, 1, 2)
SCALE = 10**10
COUNT = 39


def taper(n):
    """Odd Chebyshev polynomial, represented by a positive sum of cosines."""
    # P_k = 49^k T_k(50*cos(theta)/49). Combine contributions at ±j.
    prev, now = [1], [0, 50]
    for _ in range(1, 2 * n - 1):
        out = [0] * (len(now) + 1)
        for i, a in enumerate(now):
            out[i + 1] += 50 * a
            out[abs(i - 1)] += 50 * a
        for i, a in enumerate(prev):
            out[i] -= 49**2 * a
        prev, now = now, out
    assert not any(now[::2]) and min(now[1::2]) > 0
    return [F(v, sum(now)) for v in now[1::2]], F(49 ** (2 * n - 1), sum(now))


def reciprocal(cols, areas, front, count):
    """Row per launch seam. Compute the same table with three reverse pulses."""
    edges = sorted(set().union(*(cols[i].keys() for i in range(len(cols)))))
    address = {e: i for i, e in enumerate(edges)}
    face = [[(address[e], w) for e, w in v.items()] for v in cols]
    scale = lcm(*(9 * a.numerator for a in areas))
    weights = [int(scale / (9 * a)) for a in areas]

    def trace(j):
        # n_t+1 = (2-K/9)n_t - n_t-1. Store scale^t times each electric reading.
        x = [cols[j].get(e, 0) for e in edges]
        old = x.copy()
        total = [0] * len(edges)
        den = 1
        for t in range(count):
            row = [F(-(2 * s + a), 6 * den) for s, a in zip(total, x, strict=True)]
            yield row
            total = [(s + a) * scale for s, a in zip(total, x, strict=True)]
            nxt = [
                2 * scale * a - (scale**2 if t else scale) * b
                for a, b in zip(x, old, strict=True)
            ]
            for c, w in zip(face, weights, strict=True):
                z = sum(x[i] * v for i, v in c) * w
                if z:
                    for i, v in c:
                        nxt[i] -= v * z
            den *= scale
            old, x = x, nxt

    return edges, zip(*(trace(j) for j in front), strict=True)


def verify(cols, areas, front, edge, curl, history):
    """Actual single-port transfer, no reciprocal shortcut."""
    initial = {edge: 1}
    steps = pilot.direct(cols, [int(6 * a) for a in areas], initial, len(history) - 1)
    total = [F(0)] * len(front)
    for t, measured in enumerate(history):
        field = next(steps) if t else initial
        if curl:
            assert all(len(curl[e]) == 2 for e, v in field.items() if v)
        r = [sum(w * field.get(e, 0) for e, w in cols[i].items()) for i in front]
        assert list(measured) == [
            -(2 * a + b) * F(1, 6) for a, b in zip(total, r, strict=True)
        ]
        total = [a + b for a, b in zip(total, r, strict=True)]


def census(matrices, contacts):
    """No chart, launch strengths beyond the fixed unit, or population supplied."""
    weights, delta = taper(len(matrices))

    def entry(i, j):
        return (
            2
            * sum(w * row[i][j] for w, row in zip(weights, matrices, strict=True))
            / SCALE**2
        )

    est = [[entry(i, j) for j in PROBES] for i in PROBES]
    assert max(est[i][i] for i in PROBES) < 9
    # Euclidean column error for vectors with sqrt(2w) time weights.
    noise = F(ceil((2 * contacts) ** 0.5), 2 * SCALE)
    assert noise**2 >= F(2 * contacts, 4 * SCALE**2)
    rounding = 6 * noise + noise**2
    assert 9 + rounding < 10 * (1 - delta)
    radius = rounding + 10 * delta

    # J is positive. Every entry error due to the time window is ≤ delta sqrt(Jii Jjj).
    def off(i, j):
        return -est[i][j]

    bands = []
    for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        assert off(j, k) > radius
        limits = [
            est[i][i] + u + (off(i, j) + u) * (off(i, k) + u) / (off(j, k) - u)
            for u in (-radius, radius)
        ]
        assert limits[0] > 0
        bands.append(limits)
    i, j = max(combinations(PROBES, 2), key=lambda ij: off(*ij))
    full = [
        bands[i][slot] * bands[j][slot] / (off(i, j) - u)
        for slot, u in enumerate((-radius, radius))
    ]
    units = []
    for a, b in bands + [full]:
        assert ceil(6 * a) == floor(6 * b)
        units.append(ceil(6 * a))
    return dict(
        relative_bound=delta,
        rounding=rounding,
        radius=radius,
        windows=[[float(v) for v in pair] for pair in bands + [full]],
        corners=units,
        estimate=[[float(x) for x in r] for r in est],
    )


def collect(cols, areas, front, count):
    edges, stream = reciprocal(cols, areas, front, count)
    hashes = sha256()
    panels = []
    example = []
    used = set()
    exact = []
    for panel in stream:
        if len(front) == 4:
            used.update(edges[v] for r in panel for v, x in enumerate(r) if x)
            exact.append(
                sp.Matrix(
                    4,
                    4,
                    lambda i, j: 2
                    * sum(
                        x * y
                        for x, y in zip(panel[i], panel[j], strict=True)
                        if x and y
                    ),
                )
            )
        rows = [[round(x * SCALE) for x in r] for r in panel]
        example.append([r[edges.index(min(cols[front[0]]))] for r in panel])
        hashes.update(json.dumps(rows, separators=(",", ":")).encode())
        panels.append(
            [
                [sum(x * y for x, y in zip(a, b, strict=True)) for b in rows]
                for a in rows
            ]
        )
    return panels, hashes.hexdigest(), example, exact, sorted(used)


def complete(changed):
    loop = group.pulse
    raw = (loop.RUNS / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == loop.MANIFEST
    run = json.loads(raw)["runs"][1]
    assert (
        run["level"] == 2
        and sha256((loop.RUNS / run["archive"]).read_bytes()).hexdigest()
        == run["archive_sha256"]
    )
    c = loop.charts.sphere_chart("observer 0", "registered", *loop.charts.archive(2))
    front = group.homes(c)[0]
    assert front == list(PROBES)
    areas = list(c.areas)
    if changed:
        j = max(set(range(len(areas))) - set(front), key=lambda i: areas[i])
        areas[j] -= F(3, 2)
    assert all(len(col) <= 9 * a for col, a in zip(c.curl, areas, strict=True))
    pol = loop.polynomial(c.curl, areas, len(c.seams))
    assert gap.positive_gap(pol)
    graph = nx.Graph(c.seams)
    books = [pilot.book(graph, e)[:2] for e in c.seams]
    tables, digest, sample, _, _ = collect(c.curl, areas, front, COUNT)
    verify(c.curl, areas, front, min(c.curl[front[0]]), None, sample)
    answer = census(tables, len(c.seams))
    assert answer["corners"] == [int(6 * areas[i]) for i in front] + [
        int(6 * sum(areas))
    ]
    return dict(
        archive=run["archive_sha256"],
        changed=changed,
        home=0,
        faces=front,
        transfers=len(books),
        first_book=books[0],
        books_sha256=sha256(str(books).encode()).hexdigest(),
        gap_sha256=sha256(str(list(map(str, pol))).encode()).hexdigest(),
        means_sha256=digest,
        example=sample,
        products=tables,
        answer=answer,
    )


def local(root=None):
    s, cols, n, d, _, _, graph, parts, _ = pilot.geometry(root)
    front = sorted(set(parts[pilot.HOME].values()))
    assert front == [1, 2, 5] and max(d[j] for j in front) == 1
    areas = [F(m, 6) for m in n]
    sides = pilot.signs(cols)
    tested = front + [9]
    assert max(d[j] for j in tested) == 2
    assert [areas[j] for j in tested] == [1, 1, 5, 2]
    for j in tested:
        x = cols[j]
        for nxt in pilot.direct(cols, n, x, 9):
            assert all(len(sides[e]) == 2 for e, v in x.items() if v)
            x = nxt
        assert all(len(sides[e]) == 2 for e, v in x.items() if v)
    panels, digest, sample, exact, used = collect(cols, areas, tested, 10)
    books = [pilot.book(graph, e)[:2] for e in used]
    target = min(cols[front[0]])
    trial = pilot.book(graph, target)[:2]
    verify(cols, areas, tested, target, sides, sample)
    # Reconstruct the symmetric contact array at release, including the outside.
    gram = [[round(F(36 * v, SCALE**2)) for v in row[:3]] for row in panels[0][:3]]
    assert all(
        sum(cols[j].get(e, 0) * w for e, w in cols[i].items()) == gram[u][v]
        for u, i in enumerate(front)
        for v, j in enumerate(front)
    )
    cross = [-gram[u][v] * sum(gram[3 - u - v]) for u, v in combinations(PROBES, 2)]
    assert cross == [14, 2, 12]

    # Seven delays can mimic many different area totals on the first three loops.
    ids = [0, 1, 2, 4, 5, 6, 7]
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    M = sp.Matrix([[exact[k][i, j] for k in ids] for i, j in pairs] + [[1] * 7])
    a = [1, 1, 5, 2]
    scale = sp.Matrix([a[i] if i == j else 0 for i, j in pairs] + [1])
    slope = sp.Matrix([a[i] * a[j] for i, j in pairs] + [0])
    mimics = []
    for reciprocal in [F(0), F(1, 200)]:
        b = scale - slope * reciprocal
        w = M.inv() * b
        assert min(w) > 0 and sum(w) == 1 and M * w == b
        miss = sum(
            weight * exact[k][3, 3] for k, weight in zip(ids, w, strict=True)
        ) - (2 - 4 * reciprocal)
        assert miss > 0
        mimics.append(
            dict(inverse=reciprocal, weights=list(map(float, w)), excess=float(miss))
        )
    # One additional square separates every nonnegative mixture of all ten delays.
    coefficients = [-796, -999, 66, -128, 177, -76, 652]
    full = pairs + [(3, 3)]
    assert (
        sum(v * a[i] for v, (i, j) in zip(coefficients, full, strict=True) if i == j)
        == 0
    )
    assert (
        sum(v * a[i] * a[j] for v, (i, j) in zip(coefficients, full, strict=True)) == 0
    )

    def form(g):
        return sum(v * g[i, j] for v, (i, j) in zip(coefficients, full, strict=True))

    lower = [form(g) for g in exact]
    rounded = [form(sp.Matrix(v)) * F(2, SCALE**2) for v in panels]
    assert min(lower) > F(37, 100) and min(rounded) > F(37, 100)
    assert sum(map(abs, coefficients)) * F(1, 10000) < F(37, 100)

    def terms(v):
        return [F(2 * v[i][j], SCALE**2) for i, j in combinations(PROBES, 2)]

    return dict(
        manifests=s["manifests_sha256"],
        survey=s["ports_sha256"],
        home=pilot.HOME,
        faces=tested,
        transfers=len(books),
        books_sha256=sha256(str(books).encode()).hexdigest(),
        ages=ids,
        interpolation=mimics,
        coefficients=coefficients,
        scores=list(map(float, lower)),
        rounded_scores=list(map(float, rounded)),
        first_book=trial,
        means_sha256=digest,
        example=sample,
        products=panels,
        contacts=gram,
        opposite_products=cross,
        off_diagonal=[[float(x) for x in terms(v)] for v in panels],
    )


def record(root=None):
    return dict(
        release="20261203-electric-seams-v1",
        manifest=group.pulse.MANIFEST,
        counts_per_unit=SCALE,
        level2=[complete(c) for c in (False, True)],
        level202=local(root),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), default=str, indent=2))
