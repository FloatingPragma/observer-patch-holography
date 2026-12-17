"""Exact receiver counts, two independent readings and failed source identifications."""

import json
from fractions import Fraction as Q
from math import hypot, pi, sin
from pathlib import Path

import pytest

from . import local_exchange as a


def test_eight_allowed_comparisons_and_preparation_controls():
    got = a.report()
    saved = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
    for x, y in zip(got.pop("probes"), saved.pop("probes"), strict=True):
        assert x == pytest.approx(y, abs=1e-13, rel=0)
    assert got.pop("nats_per_exchange_action") == pytest.approx(
        saved.pop("nats_per_exchange_action"), abs=1e-13, rel=0
    )
    assert got == saved
    assert got["joint_7_11"] == [[512] * 3, [512] * 3, [512, 512, 0]]
    assert got["guarded_counts"] == [1536, 1536, 1024]
    assert got["unguarded_7"] == [6144, 6144, 4096]
    assert got["split_on_2"] == [[768, 768, 512]] * 2
    assert got["split_on_10"] == [[1024, 1024, 512], [512] * 3]
    assert got["checked_pairs"] == 98


def test_opposite_port_and_observer_zero_predict_each_detector():
    intervals = []
    for k, j, count in [(7, 4, 2), (11, 3, 3)]:
        p = a.swap(k)
        w = hypot(pi / 4, j * j / 216)
        assert p == pytest.approx((pi * sin(w) / (4 * w)) ** 2, abs=1e-14)
        forecasts = a.from_c(k)
        assert len(forecasts) == count
        for pred in forecasts:
            assert p in pred
            assert abs(pred - p) < 1e-5
        intervals.append(forecasts)
    assert all(not l.overlaps(r) for l in intervals[0] for r in intervals[1])


def test_same_local_change_different_joint_answer():
    panel, data, totals, pairs = a.register()
    ts = a.variations(data, totals, pairs)
    t = a.mix(ts, a.SIGN)
    assert a.projected(t, a.local_bin).get(2, 0) == 0
    assert a.projected(t, a.other_bin)[2] == Q(1, 3)
    d = a.projected(t, lambda h: (a.other_bin(h), a.local_bin(h)))
    assert sum(d.values()) == 0 and (2, 2) not in d and d
    t = a.mix(ts, a.SEPARATE)
    for n in panel[0]:
        assert not a.projected(t, lambda h, n=n: a.record(panel, h, (n,)))
    assert not a.projected(t, lambda h: a.record(panel, h, (790, 1113)))
    origin = panel[0].index(1118)
    joined = a.projected(t, lambda h: (a.local_bin(h), h[2][origin] == 1))
    assert joined[1, True] == -Q(5, 2)
    assert joined[2, True] == Q(1, 2)


def test_three_outcome_register_with_one_matched_terminal_bit():
    panel, data, totals, pairs = a.register()
    origin = panel[0].index(1118)

    def read(h):
        return a.local_bin(h), int(h[2][origin] == 1)

    # Each column returns the signed transfer in one zero-count class.
    kernel = {
        (0, 0): (-7, 24, -18),
        (0, 1): (2, -3, 0),
        (1, 0): (-6, 18, -12),
        (1, 1): (0, 0, 0),
        (2, 0): (-4, 3, 0),
        (2, 1): (-4, 3, 0),
    }
    for (x, _), t in zip(pairs, a.variations(data, totals, pairs), strict=True):
        answer = a.response(t, {h: kernel[read(h)] for h in t})
        assert answer == tuple(int(a.e.classify(x) == z) for z in (1, 2, 3))


def det(m):
    if not m:
        return Q(1)
    i = next(i for i, row in enumerate(m) if row[0])
    piv = m[i][0]
    rest = [
        [x - y * row[0] / piv for x, y in zip(row[1:], m[i][1:], strict=True)]
        for row in m[:i] + m[i + 1 :]
    ]
    return (-1) ** i * piv * det(rest)


def test_unique_signed_combination_and_positive_price_obstruction():
    panel, data, totals, pairs = a.register()
    start = a.initial(panel)
    _, edges, _ = panel
    book = {h: a.marks(edges, start, h) for h in data}
    variations = a.variations(data, totals, pairs)
    rows = [a.response(t, book) for t in variations]
    assert {i for row in rows for i, v in enumerate(row) if v} == {
        5,
        6,
        7,
        8,
        9,
        10,
        11,
        32,
    }
    basis = [[rows[i][j] for j in (*range(5, 12), 32)] for i in a.BASIS]
    assert det(basis) == Q(1, 186624)
    for (x, _), r in zip(pairs, rows, strict=True):
        # Powers of 2 and 3 in the predicted entropy multiplier.
        u, v = -r[32] - 12 * r[11], -3 * (r[6] + r[8])
        powers = 5 * u + 8 * v, -3 * u - 5 * v
        assert all(p.denominator == 1 for p in powers)
        z = a.e.classify(x)
        assert Q(2) ** int(powers[0]) * Q(3) ** int(powers[1]) == Q(z + 1, z)
    for coeffs, expected, ratio in (
        (a.SEPARATE, {5: 1, 6: -1}, Q(256, 243) ** 3),
        (a.SIGN, dict.fromkeys((6, 7, 10), Q(1, 3)), Q(243, 256)),
    ):
        t = a.mix(variations, coeffs)
        assert {i: v for i, v in enumerate(a.response(t, book)) if v} == expected
        product = Q(1)
        for i, c in coeffs.items():
            x, y = pairs[i]
            product *= Q(totals[x], totals[y]) ** c
        assert product == ratio
