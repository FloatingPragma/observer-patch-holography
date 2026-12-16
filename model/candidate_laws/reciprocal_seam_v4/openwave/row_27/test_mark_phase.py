"""Compare all mirror orders to exact independent direct-transfer fractions."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json

import numpy as np

from . import mark_phase as m


def test_registration():
    record = json.loads(m.OUT.read_text())
    assert record == json.loads(json.dumps(m.report()))
    assert Counter(record["orders"]) == {"4": 4, "6": 61, ".": 496}
    assert record["component_size_and_relaxed_count"] == [[16, 1], [18, 7]]
    assert record["control"]["actual_square"] == 3
    # Compare each matched leg with the signed registration withheld by the decoder.
    site = {n: (sheet, (u, v)) for n, sheet, u, v in record["layouts"]}
    registered, _ = m.clock.registration()
    for group in registered:
        assert all([site[i][0], site[j][0]] == [1, 2] for i, j in group)
        for (i, j), v in zip(
            combinations(group, 2), record["range_squares"], strict=True
        ):
            assert (
                sum(
                    m.squared(site[x][1], site[y][1]) for x, y in zip(i, j, strict=True)
                )
                == 2 * v
            )


def test_exact_two_tap_order_and_gain():
    h = m.clock.h
    ports, areas = h.field.chart()
    g = h.gram(ports)
    record = json.loads(m.OUT.read_text())
    pairs = list(combinations([x[0] for x in record["layouts"]], 2)) + [m.CONTROL]
    early = []
    late = []
    direct = []
    for i, j in pairs:
        first = []
        second = []
        for p in ports[i][:2]:
            for q in ports[j][:2]:
                assert all(areas[f] > 0 for f in p.keys() | q.keys())
                x = sum(Q(a * q.get(u, 0), 3 * areas[u]) for u, a in p.items())
                y = sum(
                    Q(a * b * g[u][v], 27 * areas[u] * areas[v])
                    for u, a in p.items()
                    for v, b in q.items()
                )
                first.append(x)
                second.append(2 * x - y)
        a, b, c, d = first
        p, q, r, s = second
        direct.append(any(first))
        early.append(a * d - b * c)
        late.append(a * s + d * p - b * r - c * q)
    order = "".join(
        "4" if x else "6" if y else "." for x, y in zip(early, late, strict=True)
    )
    assert order == record["orders"] + "6" and sum(direct[:-1]) == 70
    assert min(abs(x) for x in early if x) == Q(1, 45)
    assert min(abs(y) for x, y in zip(early, late, strict=True) if not x and y) == Q(
        1, 405
    )
    # Independent invertible local read and drive mixing on one example per class.
    examples = [order.index(q) for q in "46."] + [len(pairs) - 1]
    samples = m.echoes([pairs[i] for i in examples])
    one, two = m.phase(samples).T
    for j, i in enumerate(examples):
        assert abs(one[j] - float(early[i] ** 2)) < 1e-13
        if not early[i]:
            assert abs(two[j] - float(late[i] ** 2)) < 1e-13
    rotated = np.array([[1, 2], [0, 2]]) @ samples @ np.array([[0, 1], [3, 0]])
    np.testing.assert_allclose(
        m.phase(rotated), -6 * m.phase(samples), atol=1e-13, rtol=0
    )
