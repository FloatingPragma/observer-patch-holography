"""Independent checks for the ordinary 80-home Crossing reader."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
import json

import pytest

from . import free, paired, reader, trial


def equalities(near, d):
    # A nonempty disagreement has degree two at a vertex. The two
    # neighbours across that cut must have equal opening bits.
    edges = []
    for i, adj in enumerate(near):
        other = [j for j in adj if (d >> i ^ d >> j) & 1]
        if other:
            assert len(other) == 2
            edges.append(tuple(other))
    return edges


def cost(edges):
    labels = list(range(80))
    for a, b in edges:
        i, j = labels[a], labels[b]
        if i != j:
            labels = [j if x == i else x for x in labels]
    return 80 - len(set(labels))


def test_cycle_bounds():
    near = trial.neighbours(1)
    counts, lower, upper = free.bounds()
    modes = free.elements(free.hidden(near, 0))
    assert len(set(modes)) == 4096
    edges = [equalities(near, d) for d in modes if d and not d & 1]
    measured = Counter(map(cost, edges))
    assert measured == counts
    assert min(measured) == 18
    small = [e for e in edges if cost(e) == 18]
    assert len(small) == 12
    assert upper == sum(Fraction(1, 1 << cost(e)) for e in edges)
    assert lower == Fraction(12, 1 << 18) - sum(
        Fraction(1, 1 << cost(x + y)) for x, y in combinations(small, 2)
    )
    assert Fraction(45772, 10**9) < lower < upper < Fraction(45791, 10**9)


def test_dark_modes():
    near = trial.neighbours(1)
    for u in (0, 1, paired.BANKS[0], 0x76979C359EF59B3F7A51):
        # Direct word traces, one pulse at a time, without the row propagation.
        responses = [reader.free(near, u, 1 << i, 10) for i in range(80)]
        hidden = set(free.elements(free.hidden(near, u)))
        for stop in (4, 10):
            columns = [
                paired.pack(
                    [v ^ w for v, w in zip(y[: stop - 1], y[1:stop], strict=True)]
                )
                for y in responses
            ]
            assert len(hidden) == 1 << (80 - len(paired.span(columns)))
        for d in free.hidden(near, u):
            assert set(reader.free(near, u, d, 10)) == {d}


def test_dual_rows():
    near = trial.neighbours(1)
    for u, d in [
        (0, 1),
        (12345, paired.ALL ^ 28),
        (0x7C76FE409328214AA411, 0xF2345668C0ABD239FB00),
    ]:
        for a in (0, 1 << 79, 111111):
            y = (d,) + reader.free(near, u, d, 7)
            paths = free.forms(near, u, y)
            c, first, delta = paired.response(d, a, u)
            assert paired.pack(reader.apply(row, a) for row in paths[1:]) == first & (
                (1 << 560) - 1
            )
            for t, h, r in free.contrast_rows(near, range(80), y, paths):
                assert (a & r).bit_count() % 2 == (
                    (c ^ delta) >> ((t - 1) * 80 + h)
                ) & 1


def test_rejections():
    assert free.solve([(1, 1), (1, 0)]) == []
    with pytest.raises(ValueError):
        free.solve([])
    with pytest.raises(ValueError):
        free.measure({0: ()})
    assert free.measure({}) is None


def test_only_delivered_openings_and_authored_words():
    from ..janus_exchange.law import Entry

    books = [[Entry(i, i, (i,), ((i, i),)) for i in range(13)] for _ in range(80)]
    selected = free.prefix(books, (0, 18))
    assert set(selected) == {0, 18}
    for rows in selected.values():
        assert [x.reply for x in rows] == [None, None, *range(2, 9)]
        assert all(not x.received and x.new == ((i, i),) for i, x in enumerate(rows))


def test_unprepared():
    actual = free.run()
    assert actual == json.loads(free.RECORD.read_text(encoding="utf-8"))
    row = actual["scores"]
    assert row["unanimous"] == row["releases"] == 24
    assert row["groups"] == row["two_differences"] == row["four_launches"] == 72
    assert (
        row["resolved"] == row["uniform_tick_rejected"] == row["uniform_rejected"] == 72
    )
    assert row["targets"] == 5760 and row["product_targets"] == 11520
    assert row["change_misses"] == row["contrast_misses"] == row["product_misses"] == 0
