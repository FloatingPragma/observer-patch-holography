"""Pick the guide on contact records. Score first reports before using the World charts."""

from itertools import pairwise

import networkx as nx
import numpy as np

from .....openwave.row_04 import field_extra
from .....openwave.world import lens_archive as lens
from .. import charge as c

PATH = (1109, 1154, 1166, 1167, 1165, 1162, 1163, 1161, 1114,
        1115, 1113, 790, 796, 785, 1106, 1118, 1119, 1117)
GROUPS = ((0, 4), (1, 3, 5), (2, 6), (7,))


def enrolled(rows):
    g = nx.Graph()
    g.add_nodes_from(rows)
    closed = set(rows)
    for x, row in rows.items():
        for y, rank in lens.links(row).items():
            if rank and y not in rows:
                closed.discard(x)
            elif rank:
                assert lens.links(rows[y])[x] == rank
                g.add_edge(x, y, rank=rank)
    return g, closed


def groups(g, path):
    edges = list(pairwise(path))
    order = sorted(range(len(edges)), key=lambda k: g.edges[edges[k]]["rank"])
    layers = c.release.layers([edges[k] for k in order])
    return tuple(tuple(sorted(order[k] for k in layer)) for layer in layers)


def select(g):
    """Count all oriented paths, including reversals. No chart or receipt column enters."""
    def extend(path):
        if len(path) == 18:
            yield path
        else:
            for y in g[path[-1]]:
                if y not in path:
                    yield from extend((*path, y))

    total = four = 0
    same = []
    for x in g:
        for path in extend((x,)):
            total += 1
            a, b = groups(g, path[:9]), groups(g, path[9:])
            if len(a) == len(b) == 4:
                four += 1
                if a == b:
                    same.append(path)
    return min(same), (total, four, len(same))


def bounds(g, closed, calibration, visible, distances):
    """Only six target reports plus the held receiver's non-target calibration."""
    assert set(visible).isdisjoint(calibration)
    assert len(distances) == 6 and all(len(v) == 6 for v in visible.values())
    brackets = {}
    for x, counts in visible.items():
        pairs = list(zip(counts, distances, strict=True))
        for y, d in nx.single_source_shortest_path_length(g, x).items():
            if y in calibration:
                pairs.append((calibration[y], d))
        # A known walk may overestimate a distance, so only subtract its
        # length from the known count. Mutual ranges are exact in both directions.
        lower = max(max(t-d for t, d in pairs),
                    max(d-t for t, d in pairs[:6]))
        brackets[x] = int(lower), int(min(t+d for t, d in pairs))
    # If all contacts are visible, the shortest path must use one of them.
    lo = {**calibration, **{x: a for x, (a, _) in brackets.items()}}
    for x in closed.intersection(visible):
        a, b = brackets[x]
        brackets[x] = max(a, 1+min(lo[y] for y in g[x])), b
    return brackets


def trials(rows, g, closed):
    names = [int(x) - lens.BASE for x in lens.stream.PANEL]
    mutual = lens.stream.inputs()[1].astype(int)
    target = [x for x in PATH if x not in names]
    records = {}
    for x, row in rows.items():
        info = lens.assess.record(np.frombuffer(bytes.fromhex(row[7]), lens.stream.ROW)[0])
        assert info["key"] == x+lens.BASE
        records[x] = info["versions"]
    for k in range(len(names)):
        seen = [j for j in range(len(names)) if j != k]
        visible = {x: [records[x][j] for j in seen] for x in target}
        calibration = {x: v[k] for x, v in records.items() if x not in target}
        result = bounds(g, closed, calibration, visible, mutual[k, seen])
        for x, (a, b) in result.items():
            yield k, x, a, b, records[x][k]


def ranks(rows):
    """Nine times the centre of the occupied seats at each completed shift."""
    data = lens.ldc(rows)
    keys = [x+lens.BASE for x in PATH]
    chart = {r[0]: r[-1] for r in data["rows"]}
    lifted = np.array([chart[x] for x in keys])

    def span(points):
        sums = [points[i:i+9].sum(axis=0) for i in range(10)]
        return int(np.linalg.matrix_rank(np.diff(sums, axis=0)))

    for indices in ([0, 1, 2, 3], [0, 1, 4, 3]):
        pts = lifted[:, indices]
        assert np.all(abs(np.diff(pts, axis=0)).max(axis=1) == 1)
        yield span(pts)
    for view in data["views"]:
        yield span(np.array([view[x] for x in keys]))


def report():
    rows = field_extra.registration()
    g, closed = enrolled(rows)
    name, tally = select(g)
    assert name == PATH and groups(g, PATH[:9]) == groups(g, PATH[9:]) == GROUPS
    folds = list(trials(rows, g, closed))
    assert len(folds) == 98 and all(a <= b == t for _, _, a, b, t in folds)
    return dict(manifest=lens.stream.PIN, base=lens.BASE, path=list(PATH), paths=list(tally),
                priority=[g.edges[e]["rank"] for e in pairwise(PATH)],
                ties=[list(z) for z in folds if z[2] < z[3]], ranks=list(ranks(rows)))


if __name__ == "__main__":
    print(report())
