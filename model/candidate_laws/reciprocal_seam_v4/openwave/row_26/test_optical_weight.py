"""Verify the terminal calibration and the gain-free interference test."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

import pytest

from ...runner import check
from . import contact_transfer
from . import optical_weight as ow


def test_independent_terminal_decode():
    receipt = ow.report()
    check(receipt, json.loads(ow.OUT.read_text()))
    left, right = json.loads(contact_transfer.INPUT.read_text())["trials"][:2]

    def range_of_r(p, o, eps):
        return [(0.5 - o + x) / (p + y) for x, y in product([-eps, eps], repeat=2)]

    a, b = [range_of_r(t["hop"], t["odd"], 0.0002) for t in (left, right)]
    scales = [(x - y) / 4 for x, y in product(a, b)]
    assert min(scales) > 0
    for row in receipt["active"]:
        n = row["n"]
        assert row["decoded"] == [5 * n - 1, 5 * n - 1, 4 * n - 1, n - 1]
        if n:
            assert row["common"] == "1/9" and row["predict_last"] == str(n - 1)
        else:
            assert row["common"] is row["predict_last"] is None
        for (p, o), expected in zip(row["hop_minus"], row["decoded"], strict=True):
            ratios = range_of_r(p, o, 0.001)
            worst = max(abs(0.5 - r / s - expected) for r, s in product(ratios, scales))
            assert worst < 0.32


def test_multiple_launch_replay_and_causal_boundary():
    for n in (-1, 0, 1, 2):
        p, labels, e, pairs, bk = ow.bs.prepare(n - 1, -3 * n)
        g = p.chart
        parked = e.copy()
        _, jumps = ow.bs.launch(p, labels, e, [F()] * len(g.area), pairs)
        rows = ow.contrast(g, jumps)
        # Replay the two full preparations with integrated magnetic readings.
        b, c = [F()] * len(g.area), [F()] * len(g.area)
        for k in range(3):
            x, y = [sum(e[d] for d in g.boundary[g.index[t]]) for t in (bk, bk[::-1])]
            assert x - y == 9 * k * n
            if not k:
                assert x == y == -17 - 4 * n
            a, q = e, parked
            e, b = ow.wave.advance(g, a, b)
            parked, c = ow.wave.advance(g, q, c)
            for key, tap in ow.TAPS.items():
                d = ow.wave.link(*tap)
                assert rows[key][k] == (e[d] - a[d]) - (parked[d] - q[d])
        assert e[bk] == n - 1
        assert ow.ratio(rows) == 1
        assert ow.infer(rows) == (F(1, 9), F(1, 18), 1, F(13, 12))
        assert rows["BK"][1] / rows["BK"][0] == F(13, 12)
        assert [rows[k] for k in ("D4", "D5", "D8")] == [
            [0, 0, F(v, 729)] for v in (7, 7, 4)
        ]


def test_unequal_and_common_rescaling():
    p, labels, e, pairs, _ = ow.bs.prepare(0, -3)
    g = p.chart
    _, jumps = ow.bs.launch(p, labels, e, [F()] * len(g.area), pairs)
    rows = ow.contrast(g, jumps)
    fake = ow.contrast(g, jumps, F(1, 10))
    assert fake["BK"][0] == rows["BK"][0]
    assert fake["D5"][:2] == [0, F(-2, 405)]
    with pytest.raises(ValueError, match="early"):
        ow.infer(fake)
    for data, target in [(fake, F(9, 11)), (rows, F(1))]:
        gains = {
            k: [F(i, 7) * x for x in v] for i, (k, v) in enumerate(data.items(), 1)
        }
        assert ow.ratio(gains) == target
        if target == 1:
            assert ow.infer(gains) == ow.infer(rows)
    # A common change h -> 2h, A -> 4A preserves every electric response.
    h = F(2, 3)
    pulse = defaultdict(F)
    for d, j in jumps.items():
        ow.bs.fr.outside.add(pulse, d, j)
    b = [F()] * len(g.area)
    for k in range(3):
        last = pulse.copy()
        for i, boundary in enumerate(g.boundary):
            b[i] -= h * sum(last[t] for t in boundary)
            for t in boundary:
                ow.bs.fr.outside.add(pulse, t, h * b[i] / (4 * g.area[i]))
        for key, tap in ow.TAPS.items():
            d = ow.wave.link(*tap)
            assert pulse[d] - last[d] == rows[key][k]


def test_error_at_k():
    data = ow.report()["increments"]
    for signs in product([-1, 1], repeat=6):
        rows = {}
        for i, k in enumerate(("L", "R", "BK")):
            rows[k] = [F(data[k][j]) + F(signs[2 * i + j], 100000) for j in range(2)]
        assert abs(ow.ratio(rows) - 1) < F(1, 400)
