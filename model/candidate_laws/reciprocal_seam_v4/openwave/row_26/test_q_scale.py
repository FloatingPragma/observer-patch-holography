"""Two physical scale proposals for the same four raw records."""

from fractions import Fraction as F
from math import isclose, log

from ..row_27 import q_reciprocal as r


def frame(g, a):
    # Only interior 12 and 1 vary, so no omitted exterior term is changed.
    edges = [
        (i, j)
        for i, rim in enumerate(g.boundary)
        for d in rim
        if i < (j := g.index.get(d[::-1], -1))
    ]
    k = [F(x, 6) for x in g.area]
    w = F(1, 54)
    u = [F(0)] * len(k)
    for i, j in edges:
        u[i] += w * a[i] * (a[i] - a[j])
        u[j] += w * a[j] * (a[j] - a[i])
    return k, w, edges, u


def test_action_and_potential():
    g = r.q.apparatus()[0].chart
    q, m, b = r.MAIN
    n = len(g.area)
    x = [F(i % 7 - 3, 11) for i in range(n)]
    y = [F(i % 5 - 2, 7) for i in range(n)]
    changes = []
    for aq, ab in ((2, 1), (1, 2)):
        a = [F(1)] * n
        a[q], a[b] = F(aq), F(ab)
        k, w, edges, u = frame(g, a)
        assert len(edges) == 424
        assert sum(u) == w * sum((a[i] - a[j]) ** 2 for i, j in edges)
        assert sum(u[i] / a[i] for i in range(n)) == 0
        kinetic = sum(k[i] * (a[i] * y[i] - a[i] * x[i]) ** 2 for i in range(n))
        raw = kinetic - w * sum((a[i] * x[i] - a[j] * x[j]) ** 2 for i, j in edges)
        shifted = sum(
            k[i] * a[i] ** 2 * (y[i] - x[i]) ** 2 - u[i] * x[i] ** 2 for i in range(n)
        )
        assert raw == shifted - w * sum(
            a[i] * a[j] * (x[i] - x[j]) ** 2 for i, j in edges
        )
        # Even a constant raw potential is misread if U is omitted.
        assert any(u)
        for i in r.MAIN:
            force = sum(
                w * a[i] * a[j] * (1 / a[i] - 1 / a[j])
                for d in g.boundary[i]
                if (j := g.index[d[::-1]]) >= 0
            )
            assert force + u[i] / a[i] == 0
        changes.append((a, [u[i] / (k[i] * a[i] ** 2) for i in range(n)]))
    (a, d1), (z, d2) = changes
    assert d1[q] > d2[q] and d1[b] < d2[b]
    # M has two links to Q and only one to BK.
    assert (d1[m], d2[m]) == (F(-1, 9), F(-1, 18))
    ratio = [a[i] / z[i] for i in range(n)]
    for i, rim in enumerate(g.boundary):
        if any(d[::-1] not in g.index for d in rim):
            assert ratio[i] == 1
            continue
        lap = sum(
            w * z[i] * z[g.index[d[::-1]]] * (ratio[i] - ratio[g.index[d[::-1]]])
            for d in rim
        )
        assert lap == k[i] * a[i] * z[i] * (d1[i] - d2[i])


def test_raw_and_independently_equal_turns():
    p, h, panel, ids = r.q.apparatus()
    q, _, b = r.MAIN
    g = p.chart
    for word, idx in zip(r.q.NAMES, ids, strict=True):
        first = r.q.fb.step(g, (r.q.sharp(h, panel, idx, False), [F()] * len(g.area)))
        blank = r.marked(g, first, {})[r.BRIDGE]
        aq, ab = (2, 1) if word in ("AD", "BC") else (1, 2)
        assert r.marked(g, first, {q: 1, b: -2})[r.BRIDGE] == blank
        reply = r.marked(g, first, {q: aq, b: -2 * ab})[r.BRIDGE] - blank
        assert reply == F(aq - ab, 9)
        gq = r.marked(g, first, {q: aq})[r.BRIDGE] - blank
        gb = r.marked(g, first, {b: ab})[r.BRIDGE] - blank
        assert (gq / (2 * gb)) ** 4 == F(aq**4, ab**4)


def test_stationary_table_including_sign_bias():
    # Order AD, AC, BD, BC. Supply u=v=1 and L=15 for a control.
    for outer, areas in [((1, 2), (16, 1, 1, 16)), ((0, 3), (1, 16, 16, 1))]:
        eta = log(2) / 15
        for weights in [(1, 1, 1, 1), (3, 1, 1, 2), (1, 4, 9, 3), (0, 1, 0, 0)]:
            p = [F(z, sum(weights)) for z in weights]
            a, b = (p[i] for i in outer)
            probs = (a, 1 - a - b, b)
            delta_h = -sum(x * log(x) for x in probs if x) - 1.5 * log(2)
            div = sum(
                x * log(x / y)
                for x, y in zip(probs, (F(1, 4), F(1, 2), F(1, 4)), strict=True)
                if x
            )
            delta_area = sum(x * v for x, v in zip(p, areas, strict=True)) - F(17, 2)
            assert isclose(delta_h + eta * delta_area, -div, abs_tol=1e-14)
