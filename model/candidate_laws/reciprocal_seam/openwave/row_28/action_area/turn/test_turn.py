from fractions import Fraction as Q
import json
from itertools import combinations
from math import exp, log, isclose, sqrt

from . import read


def test_replay():
    d = read.record()
    assert d == json.loads((read.HERE / "record.json").read_text())
    singles = {}
    for t in d["direct"]:
        assert t["phases"] == ["-1/108"] * 2
        singles[frozenset(t["path"])] = -sum(map(Q, t["phases"]))
    assert len(singles) == 19
    centres = set(d["centres"])
    assert sum(bool(e & centres) for e in singles) == 5
    corners = set()
    for t in d["turns"]:
        i, v, j = t["path"]
        left, right = singles[frozenset([i, v])], singles[frozenset([v, j])]
        seen = -sum(map(Q, t["phases"]))
        assert seen == left + right
        assert t["visibility_ppm_lower"] >= 989364
        assert read.cross(left, right, seen + Q(1, 270)) == -Q(1, 540)
        corners.add((v, i, j))
    assert len(corners) == 30
    assert sum(t[0] in centres for t in corners) == 6
    for r in d["paired_magnetic"].values():
        assert abs(Q(r["mean_change"]) / (2 * Q(r["phase"]))) == 6
        assert Q(r["doubled_weight_control"]) * 2 == Q(r["mean_change"])


def test_cost_controls():
    # Exact triangle average of (x-v_i).(x-v_j) from barycentric moments.
    # Vertices have unit length and mutual dot product -1/2.
    v = ((Q(1), Q(0)), (Q(-1, 2), Q(1, 2)), (Q(-1, 2), Q(-1, 2)))

    def dot(a, b):
        return a[0] * b[0] + 3 * a[1] * b[1]

    var = sum((1 + int(i == j)) * dot(i, j) / 12 for i in v for j in v)
    assert var == Q(1, 4)
    for added in [0, 1]:
        ctl = read.control(added)
        assert Q(ctl["diagonal"]) == ((1 + added) * var + dot(v[0], v[0])) / 3
        assert Q(ctl["cross"]) == ((1 + added) * var + dot(v[0], v[1])) / 3
    assert Q(read.control(0)["turn_over_direct"]) == Q(11, 5)
    assert Q(read.control(1)["turn_over_direct"]) == 2
    assert isclose(1 + 4 * log(1 / exp(-1 / 4)), 2)


def test_pair_bounds():
    def total(t):
        return sum(1 / (a * b) for a, b in combinations(t, 2))

    a, b = Q(18, 29), Q(4, 7)
    assert total((Q(1, 2), a, a)) > 9
    assert total((1 - a, b, Q(1))) == total((1 - b, Q(1, 2), Q(1))) == 9
    assert total([Q(1, 2)] * 3) == 12
    assert 3 * sqrt(3) / 2 > 2.59807
    eps = Q(1, 100)
    assert Q(9, 4) / ((1 + 9 * eps) * (1 + eps)) > Q("2.04")
