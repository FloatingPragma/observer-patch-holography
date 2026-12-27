from fractions import Fraction
from itertools import product
from math import comb, log, sqrt

from . import analysis, passage, repeat, visibility
from .. import law, reader
from ..motion.chart import links


def test_ring_probabilities():
    near = law.network.levels()[1][0].across.tolist()
    edges = links(near)
    assert edges[14] == 0
    arrivals = [[a//3 for (a,) in visibility.reader.path(edges, 0, tag)] for tag in (-1, 1)]
    for j, (h, row) in enumerate(passage.paths()):
        assert row[0] in near[h] and row[-1] in near[h]
        hits = 0
        for turns in product((-1, 1), repeat=3):
            previous, x = row[:2]
            for t in turns:
                k = near[x].index(previous)
                previous, x = x, near[x][(k-t) % 3]
            hit = (previous, x) == row[-2:]
            assert passage.connects(near, row, turns) == hit
            hits += hit
        assert hits == 1
        left, right, _, scale = visibility.weights(near, arrivals, row, 2)
        assert scale == 64
        assert [left, right] == [arm[j] for arm in analysis.FORECAST]


def test_two_fresh_receipts():
    near = law.network.levels()[1][0].across.tolist()
    for tag in (-1, 1):
        seed, marks = next(passage.launches(tag))
        data = law.turn.record(1, law.settle(1, seed, "alternating", negatives=marks))
        books = data["books"]
        reader.turn.validate(data, 1)
        passage.verify(books, reader.wiring(near), links(near), tag)
        for h, row in passage.paths():
            a, b, _, d, e = row
            p = list(reader.turn.inputs(near, b, books[b][3][1]))[near[b].index(a)]
            fresh = list(reader.turn.first_pages(near, books, e, 6))
            q = fresh[(near[e].index(d)+books[e][6][0][0]) % 3]
            assert passage.local(near, h, row, books[h][3][1], books[h][7][1]) == reader.turn.dot(p, q)
        way = passage.RINGS[20]
        route = [books[x][i][0][0] for i, x in enumerate(way[1:-1], 3)]
        assert passage.connects(near, way, route) == (repeat.votes(near, books) == 7)


def test_tails():
    for k in range(13):
        masses = [comb(12, i)*3**i for i in range(13)]
        both = 2*min(sum(masses[:k+1]), sum(masses[k:]))
        assert analysis.tails(12, k, Fraction(3, 4)) == min(1, Fraction(both, 4**12))


def test_keep_the_miss():
    data = analysis.load("passage")
    assert [row["tag"] for row in data] == [-1, 1]
    failures = []
    for row in data:
        assert row["count"] == 1024
        assert len(row["routes"]) == len(row["dots"]) == 4
        assert all(sum(x) == 1024 for x in row["dots"])
    for tag, j, k, p, lead, mean in analysis.readings(data):
        if p <= Fraction(1, 160):
            failures.append((tag, j, k))
        assert lead > 0
        assert abs(mean) + 1/3**7 < sqrt(2*log(320)/1024)
    assert failures == [(-1, 2, 382)]


def test_repeat():
    data = analysis.load("repeat")
    assert data["original"]["books"] == analysis.load("passage")[0]["books"]
    assert sum(data["original"]["counts"]) == 1024
    assert data["original"]["counts"][7] == 382
    table = data["repeat"]["counts"]
    assert len(table) == 8 and sum(table) == 4096 and table[7] == 1717
    assert all(p > Fraction(1, 140) for _, _, p in analysis.turns(table))
    assert 18.30 < analysis.lead(4096, table[7], 27/64, 382/1024) < 18.31
    assert 44500000+2048*100 <= 44800000
