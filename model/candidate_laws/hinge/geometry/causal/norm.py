"""No affine 2+1 embedding from this 3+1 chart, by exact cone duality."""

import json
from itertools import product
from fractions import Fraction

if __package__:
    from .books import here
    from .orders import extract, graph, cones
else:
    from books import here
    from orders import extract, graph, cones


def targets():
    # Independent entries are in lower triangular order.
    entries = [(i, j) for i in range(4) for j in range(i + 1)]
    for row in range(4):
        cols = [j for j in range(4) if (row, j) != (0, 0)]
        for signs in product((-1, 1), repeat=len(cols)):
            out = [1] + [0] * 9
            for j, sign in zip(cols, signs):
                out[entries.index((max(row, j), min(row, j)))] += 20 * sign
                if row == j:
                    out[0] += 20 * sign
            yield out


def weights(columns, goal):
    assert len(columns) == len(goal) == 10
    m = [[Fraction(x) for x in row] for row in zip(*columns, goal, strict=True)]
    for k in range(10):
        i = next(i for i in range(k, 10) if m[i][k])
        m[k], m[i] = m[i], m[k]
        m[k] = [v / m[k][k] for v in m[k]]
        for j in range(10):
            if j != k:
                m[j] = [x - m[j][k] * y for x, y in zip(m[j], m[k], strict=True)]
    coeff = [row[-1] for row in m]
    assert min(coeff) > 0
    assert [
        sum(c * x for c, x in zip(coeff, row, strict=True))
        for row in zip(*columns, strict=True)
    ] == goal


def check(blocks, chart, case):
    """Match the independent opening order to the full coordinate certificate."""
    edges, labels, _ = graph(extract(case))
    before, _ = cones(edges)
    need = set(map(tuple, labels))
    coords = {}
    pages = [0] * 20
    for (t, x, y, z), block in zip(chart, blocks, strict=True):
        for r, (a, b, k) in enumerate(block, 1):
            pages[a] += 1
            pages[b] += 1
            label = (a, b, k, pages[a], pages[b])
            if label in need:
                coords[label] = (t + Fraction(r, len(block) + 1), x, y, z)
    pos = [coords[tuple(item)] for item in labels]
    cert = json.loads((here / "norm.json").read_bytes())
    pairs = set()
    for goal, group in zip(targets(), cert, strict=True):
        columns = []
        signs = set()
        for i, j in group:
            d = [u - v for u, v in zip(pos[i], pos[j], strict=True)]
            s = 1 if ((before[i] >> j) & 1) or ((before[j] >> i) & 1) else -1
            signs.add(s)
            assert s * (d[0] ** 2 - sum(x * x for x in d[1:])) > 0
            columns.append(
                [
                    s * d[a] * d[b] * (1 if a == b else 2)
                    for a in range(4)
                    for b in range(a + 1)
                ]
            )
            pairs.add((min(i, j), max(i, j), s))
        assert signs == {-1, 1}
        weights(columns, goal)
    assert len({i for a, b, _ in pairs for i in (a, b)}) == 461
    assert len(cert) == 56 and len(pairs) == 305
    assert sum(s > 0 for _, _, s in pairs) == 152
