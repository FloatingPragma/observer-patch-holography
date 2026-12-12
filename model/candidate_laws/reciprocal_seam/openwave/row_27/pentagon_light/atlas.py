"""Paths on the registered Level 4 wiring. No continuum background metric."""

from fractions import Fraction as Q
from math import atan2, cos, degrees, hypot, pi, sin

import networkx as nx

from ...row_26.operational_coarea.consensus_code.instrument import require


def rings(s, centre, a, b, n=8):
    """Index the rings by successive neighbors, keeping a fixed initial spoke."""
    g = s.dual
    shell = nx.single_source_shortest_path_length(g, centre, cutoff=n)
    out = [[centre]]
    for r in range(1, n + 1):
        cycle = g.subgraph([k for k, t in shell.items() if t == r])
        require(
            nx.is_connected(cycle)
            and len(cycle) == g.degree(centre) * r
            and all(cycle.degree(x) == 2 for x in cycle),
            "Broken ring",
        )
        if r > 1:
            prev = out[-1][0]
            (a,) = [x for x in cycle if set(g[x]).intersection(out[-1]) == {prev}]
            (b,) = [x for x in cycle[a] if out[-1][1] in g[x]]
        row = [a, b]
        while len(row) < len(cycle):
            (c,) = (x for x in cycle[row[-1]] if x != row[-2])
            row.append(c)
        require(row[0] in cycle[row[-1]] and len(set(row)) == len(cycle), "Bad cycle")
        out.append(row)
    return out


def charts(s):
    require(s.poles == (0, 45, 89), "Different parent triangle")
    co = rings(s, 0, s.reverse[1, 1], s.reverse[-1, 1])
    require(
        [co[j][j // 2] for j in (2, 4, 6, 8)] == [4, 9, 43, 21],
        "Changed release centers",
    )
    flat = s.reverse[0, 10]
    a = min(s.dual[flat])
    b = min(set(s.dual[flat]) & set(s.dual[a]))
    fl = rings(s, flat, a, b)
    require(
        len(fl[1]) == 6 and all(s.dual.degree(u) == 6 for row in fl for u in row),
        "Other curvature in the control",
    )
    return co, fl


def oriented(s, f):
    ch = s.full
    return tuple(sorted((*ch.seams[i], z) for i, z in ch.curl[f].items()))


def rim(s, f):
    edges = {a if z > 0 else b: b if z > 0 else a for a, b, z in oriented(s, f)}
    nodes = [min(edges)]
    while len(nodes) < len(edges):
        nodes.append(edges[nodes[-1]])
    require(
        nodes[0] == edges[nodes[-1]] and len(set(nodes)) == len(nodes), "Missing rim"
    )
    return tuple(zip(nodes, nodes[1:] + nodes[:1], strict=True))


def neighbours(s, f):
    row = []
    for edge in rim(s, f):
        i = s.full.index[tuple(sorted(edge))]
        (v,) = [j for j, _ in s.full.sides[i] if j != f]
        row.append(v)
    return row


def direction(values):
    """First angular moment in a six-sector local calibration."""
    require(len(values) == 6, "Use only ordinary receiving hexagons")
    h = sum(values)
    x = sum(float(w / h) * cos(j * pi / 3) for j, w in enumerate(values))
    y = sum(float(w / h) * sin(j * pi / 3) for j, w in enumerate(values))
    require(hypot(x, y) > 0.05, "Unresolved direction")
    return degrees(atan2(y, x))


def separation(a, b):
    return round(abs((direction(a) - direction(b) + 180) % 360 - 180), 6)


def first(s, pole, a, b):
    """Independent rational front, including the weight of the pentagonal cell."""
    d = nx.single_source_shortest_path_length(s.dual, a, cutoff=8)
    require(0 < d[b] <= 8, "Outside survey")
    u = {a: Q(1)}
    n = {a: 1}
    bypass = {a: int(a != pole)}
    for v in sorted(d, key=d.get):
        if not 0 < d[v] <= d[b]:
            continue
        prior = [j for j in s.dual[v] if d.get(j) == d[v] - 1]
        n[v] = sum(n[j] for j in prior)
        bypass[v] = sum(bypass[j] for j in prior) if v != pole else 0
        u[v] = sum(u[j] for j in prior) / (9 * s.full.areas[v])
    row = neighbours(s, b)

    def ends(table):
        return [table[j] if d.get(j) == d[b] - 1 else 0 for j in row]

    sides = ends(u)
    require(sum(sides) == 9 * s.full.areas[b] * u[b], "Wrong aperture")
    return dict(
        first=d[b],
        magnetic=str(3 * u[b]),
        sides=list(map(str, sides)),
        last_faces=row,
        paths=ends(n),
        bypassing_centre=ends(bypass),
    )
