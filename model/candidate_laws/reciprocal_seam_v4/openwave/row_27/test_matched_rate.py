"""Independent checks on the integer cut, lower probe and conditional clock bound."""

import json
from fractions import Fraction as F
from itertools import product
from math import hypot, pi, sin, sqrt

from ...runner import check
from . import matched_rate as mr


def test_replay_and_prior_resolving_power():
    report = mr.report()
    check(report, json.loads(mr.OUT.read_text()))
    arms = report["arms"]
    for r in arms:
        m = r["level"]
        assert F(r["H_first"]) == F(13 + m, 9)
        assert F(r["KB_final_b"]) == F(1949 + m, 243)
        g, scale = pi / 4, 1 / (27 * pi)

        def probability(e, count, g=g):
            w = hypot(g, (e + 1.5) / 36)
            return (g * sin(count * w) / w) ** 2

        q = probability(4, 2) * probability(1, 2) * probability(7, 2)
        hop = probability(9 + m, 1)
        minus = 0.5 - 3 * scale * (m + 10.5) * hop
        check(r["route"], [q, q * hop, q * minus])
        for a, b, c, d in product((-1, 1), repeat=4):
            noisy = [x + y * 0.001 for x, y in zip(r["route"], [a, b, c], strict=True)]
            assert mr.decode(noisy, scale + d * 0.0002) == m


def test_held_reachability_cut():
    saved = json.loads(mr.OUT.read_text())["access"]
    assert [len(r["active"]) for r in saved] == [13, 7, 7]
    for level in (-1, 0, 1):
        p, labels, e, pairs, *_ = mr.fd.setup(level)
        g = p.chart
        b = [F()] * len(g.area)
        mr.fd.bs.launch(p, labels, e, b, pairs)
        for row in saved:
            e, b = mr.fd.bs.pw.iw.wave.advance(g, e, b)
            active = {(x, y): v for x, y, v in row["active"]}
            blocked = {tuple(x) for x in row["blocked"]}
            names = {x + mr.PREFIX for x, _ in row["labels"]}
            assert set(labels) <= names
            for x in names:
                for y in g.rows[x]:
                    if y <= 0:
                        continue
                    i, j = min(x, y), max(x, y)
                    key = (i - mr.PREFIX, j - mr.PREFIX)
                    if key in active:
                        assert y in names and active[key] == e[i, j]
                    else:
                        assert key in blocked and e[i, j].denominator > 1


def test_three_visits_separate_conditional_scales():
    report = mr.report()
    arms = report["arms"]
    for arm in arms:
        check(arm["AB"], [0.5, 1.0, 0.5])
    lo, hi = mr.bounds()
    ratio = F(arms[2]["KB_power"]) / F(arms[0]["KB_power"])
    assert 0.99915153 < lo < 1 < hi < 1.00084919 < ratio
    # Pick a common conversion so the two angles straddle pi/4.
    factor = sqrt(float(ratio))
    small = (pi / 2) / (factor + 1)
    for g in [small, factor * small]:
        assert abs(sin(g) ** 2 - 0.5) < mr.EPS
        assert abs(sin(2 * g) ** 2 - 1) < mr.EPS
        assert abs(sin(3 * g) ** 2 - 0.5) > mr.EPS
