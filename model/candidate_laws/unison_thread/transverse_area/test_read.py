"""Independent finite controls on actual signed traces and timing bounds."""

from fractions import Fraction as Q
from itertools import permutations
import json

import pytest

from . import paths, cycles, read, receipt
from ..ranging import packet


def test_extraction_and_caps():
    d = read.report()
    assert d == json.loads((paths.HERE / "results.json").read_bytes())
    for x, n in zip(d["starts"].values(), (7166, 2570, 7728), strict=True):
        group = x["panels"]["all"]
        assert group["n"] + sum(x["skipped"].values()) == n
        assert group["bounds"]["allowance"]["slack_low"] > 0.88
        assert group["returns"] >= 1
        for g, z in x["panels"].items():
            assert z["bounces"] > 0
            for witness in z["comparisons"].values():
                edges = witness["cycle"]
                assert all(e[2][0] == edges[j - 1][2][-1] for j, e in enumerate(edges))
                assert all({0, 1279}.isdisjoint(e[2]) for e in edges)
            for sensitivity in ["ideal", "allowance"]:
                a, b, c = z["bounds"][sensitivity]["radius_high"]
                assert a > b >= c > 0 and z["bounds"][sensitivity]["slack_low"] > 0


def test_one_double():
    d = json.loads((paths.HERE / "receipt.json").read_bytes())
    assert {s["receiver"] for s in d["seals"]} == {0, 1279, *receipt.HOMES}
    assert {s["active_sha256"] for s in d["seals"]} == {
        packet.archive.cases()[receipt.KEY]["seals"][0]["active_sha256"]
    }
    words, peers, *_ = packet.read(receipt.KEY)
    assert receipt.focus(words, peers) == d["trace"]
    # Independent digit check. The marker goes from 2+1 to 1+2
    # and a retained double on a single neighbour yields 70.
    for entry in d["trace"]:
        i = entry["label"] - 1
        path = entry["path"]
        cursor = 0
        for a, b in zip(path, path[1:]):
            u = peers[i, a].tolist().index(b)
            v = peers[i, b].tolist().index(a)
            assert u >= cursor and (words[i, a, cursor:u] == 70).all()
            assert words[i, a, u] == 68 and words[i, b, v] == 52
            cursor = v + 1
        assert (words[i, path[-1], cursor:] == 70).all()
    words[33, 507, 0] = 68
    with pytest.raises(ValueError):
        receipt.focus(words, peers)


def test_graph_against_all_short_cycles():
    # Parallel edges, a loop, an acyclic branch and a disconnected component.
    routes = [(0, 1), (1, 0), (1, 2), (2, 0), (3, 3), (2, 4), (0, 1), (5, 6), (6, 5)]
    x = [1, 6, 13, 9, 2, 100, 7, 1, 3]
    rows = [(j, 1, e) for j, e in enumerate(routes)]
    means = []
    for n in (1, 2, 3):
        for seq in permutations(range(len(x)), n):
            if all(routes[seq[j - 1]][-1] == routes[k][0] for j, k in enumerate(seq)):
                means.append(Q(sum(x[k] for k in seq), n))
    for small, expected in [(True, min(means)), (False, max(means))]:
        idx, m, y = cycles.certificate(rows, x, small)
        assert m == expected == Q(sum(x[k] for k in idx), len(idx))
        for (a, b), w in zip(routes, x, strict=True):
            assert (w * m.denominator - m.numerator) * (-1 if small else 1) <= int(
                y[b] - y[a]
            )
    assert cycles.certificate([], []) is None
    assert cycles.certificate([rows[j] for j in (0, 2, 5)], [100] * 3) is None


def test_rate_and_rounding():
    ring = [(4, 1, (0, 1)), (12, 1, (1, 0))]
    assert read.exposure(ring) == 16
    c = dict(steps=2, weight=300000, span=16, angles=3)
    result = read.radius(c, Q(1, 1000))
    assert result == Q(2016, 297)
    assert read.radius(c, Q(1, 10)) is None
    assert read.bound(result) >= float(result) >= read.bound(result, False)
