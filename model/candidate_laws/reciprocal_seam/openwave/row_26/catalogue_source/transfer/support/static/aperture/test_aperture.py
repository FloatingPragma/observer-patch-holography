"""Independent wave propagation, contact paths, and charge information tests."""

from collections import Counter, defaultdict
from itertools import product
import json
from math import log2

import sympy as sp

from . import read as r


def test_two_pulses():
    result = r.run()
    assert result == json.loads(r.OUT.read_bytes())
    E, C, A, _ = r.geometry()
    G = defaultdict(set)
    for a, b in E:
        G[a].add(b)
        G[b].add(a)
    survey = result["survey"]
    views = []
    for pair, receipt in zip(
        survey["positive"][0]["launch"], survey["responses"], strict=True
    ):
        peak = defaultdict(int)
        e = sp.zeros(len(E), 1)
        e[E.index(tuple(pair))] = 1
        m = sp.zeros(C.cols, 1)
        for n in range(3):
            if n:
                m -= A.inv() * (C.T * e) / 3
                e += C * m / 3
            for (u, v), z in zip(E, e, strict=True):
                if z:
                    for x in (u, v):
                        peak[x] = max(peak[x], abs(z))
        assert {str(x): str(v) for x, v in peak.items()} == receipt
        views.append(set(peak))
    assert sorted(map(len, views)) == [48, 51]
    assert views[0] & views[1] == {1073, 1074, 1075}
    T = set(survey["group"])
    assert views[0] | views[1] == T
    seen = {1055}
    for _ in range(len(T)):
        seen |= set.union(*(G[x] for x in seen)) & T
    assert seen == T
    assert {(a, b) for a in G[1055] for b in G[1047] if b in G[a]} == {(1052, 1046)}
    assert sp.Rational(survey["positive"][0]["threshold"]) == sp.Rational(1, 648)


def test_joint():
    T = set(json.loads(r.OUT.read_bytes())["survey"]["group"])

    def info(p, partners):
        both = Counter()
        for high, weight in enumerate((1 - p, p)):
            for word in product((0, 1), repeat=4):
                inside, outside = [], []
                for (u, v), bit in zip(match[high], word, strict=True):
                    for station, other, q in ((u, v, -3 * bit), (v, u, -3 * (1 - bit))):
                        (inside if station in T else outside).append(
                            (station, other if partners else 0, q)
                        )
                if weight:
                    both[tuple(sorted(inside)), tuple(sorted(outside))] += weight / 16

        def entropy(values):
            return -sum(w * log2(w) for w in values if w)

        H = entropy(both.values())
        inside, outside = Counter(), Counter()
        for (x, y), w in both.items():
            inside[x] += w
            outside[y] += w
        lh, rh = entropy(inside.values()), entropy(outside.values())
        return H - rh, lh + rh - H, H - lh

    match = [r.pairs(), r.pairs(True)]
    assert r.pairs(False, (1042, 936)) == match[1]
    for p in (0, 1 / 8, 1 / 2, 3 / 4, 1):
        h = -sum(x * log2(x) for x in [p, 1 - p] if x)
        got = info(p, True)
        for x, y in zip(got, (2 + p, 2 * (1 - p) + h, p), strict=True):
            assert abs(x - y) < 1e-12
        y = (1 + p) / 2
        g = -sum(x * log2(x) for x in [y, 1 - y] if x)
        for x, t in zip(info(p, False), (3 + h - g, 1 - p + g, p), strict=True):
            assert abs(x - t) < 1e-12
    links, D, _, _ = r.release.chart()
    b = {
        int(i): row
        for i, row in json.loads(r.release.ballots.FILE.read_bytes()).items()
    }
    for high in (True, False):
        stock, _ = r.release.setup(links, D, high, False, still=True)
        assert not r.release.service(b, stock)


def test_fragments():
    lo, hi = r.pairs(), r.pairs(True)
    assert all(
        {frozenset(x) for x in matching}
        == {
            frozenset(path[j : j + 2])
            for path in (r.X, r.Y)
            for j in range(s, len(path) - 1, 2)
        }
        for s, matching in enumerate((lo, hi))
    )
    summary = r.masks(lo, hi)
    assert len(summary["prefixes"]) == 21
    assert sum(n for _, n in summary["arbitrary"]) == 256
    for _, _, a, b, _ in summary["prefixes"]:
        assert a <= 0 and a + b <= 0
    assert sum(n for (a, _, _), n in summary["arbitrary"] if a > 0) > 0
