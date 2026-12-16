"""A launch circulation invisible to the first three Q readings after booking BC."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

from ..row_27 import rail_match as rail

OUT = Path(__file__).with_suffix(".json")
HEX = (1597177731, 1597177729, 1597176962, 1597176963, 1597176960, 1597177728)
WEIGHTS = (1, -1, -2)


class Chart:
    """Trace oriented merged cells only as needed by the receiver stencils."""

    def __init__(self, rows):
        self.rows, self.visited = rows, set()
        self.index, self.boundary, self.area = {}, [], []

    def face(self, x, y):
        if (x, y) in self.index:
            return self.index[x, y]
        i = len(self.area)
        stack, boundary, size = [(x, y)], set(), 0
        while stack:
            a, b = stack.pop()
            if (a, b) in self.index:
                assert self.index[a, b] == i
                continue
            self.index[a, b] = i
            self.visited.update((a, b))
            row = self.rows[b]
            on = a in row
            assert (b if on else -b) in self.rows[a]
            stack.append((b, abs(row[(row.index(a if on else -a) + 1) % 3])))
            if not on:
                stack.append((b, a))
            elif (b, a) in boundary:
                boundary.remove((b, a))
            else:
                boundary.add((a, b))
            size += 1
        assert size % 6 == 0
        self.area.append(size // 6)
        self.boundary.append(sorted(boundary))
        return i

    def series(self, tap, steps):
        """Pull a signed electric reading back to oriented launch circulations."""
        plus, minus = self.face(*tap), self.face(*tap[::-1])
        assert plus != minus
        old = now = {plus: F(1), minus: F(-1)}
        yield now
        for _ in range(steps):
            nxt = defaultdict(F)
            for j, x in old.items():
                nxt[j] -= x
            for j, x in now.items():
                nxt[j] += 2 * x
                for a, b in self.boundary[j]:
                    w = x / (9 * self.area[j])
                    nxt[j] -= w
                    nxt[self.face(b, a)] += w
            old, now = now, {j: v for j, v in nxt.items() if v}
            yield now


def vector(readings, i):
    return tuple(row.get(i, 0) for row in readings)


def joint(graph, tree, bc, p, q, links):
    """A triangular minor, with the first dart of each launch boundary."""

    def curl(i):
        result = defaultdict(int)
        for a, b in graph.boundary[i]:
            result[i] += 1
            result[graph.face(b, a)] -= 1
        return result

    b, c = links[2]
    six, seven = graph.face(b, c), graph.face(c, b)
    assert graph.area[six] == 2 and graph.area[seven] == 1
    assert q[0][six] == 1 and seven not in q[0]
    rows = [p[0], q[0], curl(six), curl(seven)]
    for i in range(1, 5):
        rows.extend((p[i], q[i]))
    darts = [
        (1597177786, 1597177765),
        (1597177412, 1597177415),
        (1597177415, 1597177414),
        (1597177738, 1597177785),
        (1597177773, 1597177775),
        (1597177413, 1597177421),
        (1597177774, 1597177762),
        (1597177470, 1597177465),
        (1597177762, 1597177763),
        (1597177731, 1597177729),
        (1597177819, 1597177817),
        (1597174605, 1597174607),
    ]
    diagonal = []
    for i, dart in enumerate(darts):
        j = graph.face(*dart)
        assert not any(vector(tree, j))
        col = vector(rows, j)
        assert col[i] and not any(col[:i])
        assert 18 * bc[1].get(j, 0) == -col[2] + 2 * col[3]
        diagonal.append(str(col[i]))
    return dict(darts=[list(d) for d in darts], diagonal=diagonal)


def minimum(tree, q, bc):
    # Every tree edge equates two face coefficients. All six are connected.
    incident = set().union(*tree)
    group = set(tree[0])
    for row in tree:
        assert group.intersection(row)
        group.update(row)
    assert group == incident and len(group) == 6
    rows = [*q[1:4], bc[1]]
    columns = [vector(rows, i) for i in set().union(*rows) - incident]
    # Remove zero columns. A two-term cancellation requires proportional Q.
    seen = {}
    for col in columns:
        first = next((a for a in col[:3] if a), None)
        assert first is not None
        key = tuple(a / first for a in col[:3])
        assert seen.setdefault(key, col[3] / first) == col[3] / first
    # Rule out three signed unit columns, over distinct face indices.
    signed = columns + [tuple(-v for v in col) for col in columns]
    lookup = defaultdict(set)
    for col in signed:
        lookup[col[:3]].add(col[3])
    for a, b in combinations(signed, 2):
        key = tuple(-x - y for x, y in zip(a[:3], b[:3]))
        assert all(a[3] + b[3] + w == 0 for w in lookup.get(key, ()))
    return len(columns)


def report(source=None):
    meta = json.loads(rail.FACES.read_text())
    reg = json.loads(rail.OUT.read_text())
    assert reg["chart_sha256"] == rail.CHART
    if source is None:
        rows = json.loads(OUT.read_text())["adjacency"]
    else:
        raw = source.read_bytes()
        assert sha256(raw).hexdigest() == rail.CHART
        rows = [r[:4] for r in json.loads(raw)["cases"]["second"]["rows"]]
    graph = Chart({i: rest for i, *rest in rows})
    homes = [meta["homes"][k] for k in rail.NAMES]
    links = [(homes[a], homes[b]) for a, b, *_ in reg["edges"]]
    tree = [next(graph.series(link, 0)) for link in links]
    bc = list(graph.series((meta["homes"]["B"], meta["homes"]["C"]), 1))
    q = list(graph.series(reg["panels"]["Q"]["tap"], 4))
    p = list(graph.series(reg["panels"]["P"]["tap"], 4))
    rank = joint(graph, tree, bc, p, q, links)
    cells = []
    for label in (13, 14):
        darts = sorted((i, graph.rows[i][k]) for i, k in meta["apertures"][label])
        j = graph.face(*darts[0])
        assert graph.boundary[j] == darts and graph.area[j] == meta["areas"][label]
        cells.append(j)
    j = graph.face(*HEX[:2])
    assert graph.boundary[j] == sorted(zip(HEX, HEX[1:] + HEX[:1]))
    cells.append(j)
    assert all(not any(vector(tree, i)) for i in cells)

    def value(row):
        return sum(k * row.get(i, 0) for i, k in zip(cells, WEIGHTS))

    compact = [[i, *graph.rows[i]] for i in sorted(graph.visited)]
    return dict(
        chart_sha256=rail.CHART,
        weights=list(WEIGHTS),
        hexagon=list(HEX),
        unit_Q1_Q2_Q3_BC0_BC1=[list(map(str, vector(q[1:4] + bc, i))) for i in cells],
        Q=[str(value(r)) for r in q],
        P=[str(value(r)) for r in p],
        work_per_delta=str(sum(map(value, bc))),
        free_columns=minimum(tree, q, bc),
        joint=rank,
        adjacency=compact,
    )


if __name__ == "__main__":
    result = report(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
    OUT.write_text(json.dumps(result, separators=(",", ":")) + "\n")
