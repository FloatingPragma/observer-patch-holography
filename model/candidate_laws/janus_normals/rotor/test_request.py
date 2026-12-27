"""Check orientation transport, the signed question and its two competing explanations."""
from collections import Counter
from itertools import product
from math import pi, sin, sqrt
from multiprocessing import Pool
import os

import pytest

from . import challenge, loops, request, request_kernel, service
from .. import law
from ...janus import network


def test_each_possible_question():
    # Keep coefficients of 1 and sqrt(5) separately. Each group has five
    # normals, each with four equally likely bit pairs.
    for q in law.PORTS:
        opposite = network.opp[q]
        assert law.SMALL[q] == law.SMALL[opposite]
        assert law.LARGE[q] == law.LARGE[opposite]
        for v in law.PORTS:
            totals = []
            for group in (law.SMALL[q], law.LARGE[q]):
                total = 0
                for index, bits in product(group, range(4)):
                    x, y = law.reports(v, q, (index, bits), 1, None)
                    assert law.reports(v, opposite, (index, bits), 1, None) == (x, -y)
                    total += x*y
                totals.append(total)
            lo, hi = totals
            sign = network.side(q, v)
            assert (3*lo-hi, hi-lo) == (
                (40*sign, 0) if v in (q, opposite) else (0, 8*sign))


def test_same_late_comparison():
    # Check every permitted orientation table, not just the sampled requests.
    for p, r, axis in product(law.PORTS, law.PORTS, law.AXES):
        response = service.odd(p, r)
        for j in law.SMALL[axis]+law.LARGE[axis]:
            for bits in range(4):
                x = (response[j] or (1 if bits & 2 else -1))*(1 if bits & 1 else -1)
                assert abs(x) == 1
                y = law.SIGN[axis][j]*(1 if bits & 1 else -1)
                assert network.pole(axis, x*y) == network.pole(network.opp[axis], -x*y)


def test_orientation_code():
    # One fair bit, no side receipt. Both codebooks on each line give the
    # same distribution of questions. Only one maximizes the projection.
    for v in law.PORTS:
        for a in law.AXES:
            q, other = (network.pole(a, z*network.side(v, a)) for z in (1, -1))
            assert {q, other} == {a, network.opp[a]}
            assert request.dot(v, q) > request.dot(v, other)
            assert network.side(v, q) == 1 and network.side(v, other) == -1


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_replay_request():
    with Pool(2) as pool:
        for level in (0, 1):
            row = request.trial(os.environ["OPH_REPLAY_KERNEL"], pool, level, False, count=6)
            assert row["changed"] > 0
            assert not any(hit[-1] for hit in row["hits"])


def test_pulse_count_and_order(monkeypatch):
    transmit = network.transmit
    ledger = []

    def record(level, a, b, word):
        ledger.append((a, b, word))
        return transmit(level, a, b, word)

    monkeypatch.setattr(network, "transmit", record)
    for level, sender in ((0, 2), (1, 8)):
        for seed in range(3):
            ledger.clear()
            _, _, book = request_kernel.independent((level, seed))
            assert len(ledger) == 21*len(book)
            # Request, pair, confirmation, early return question, then
            # reverse pair, confirmation and two relayed pages.
            local = [(a, word) for a, b, word in ledger if {a, b} == {sender, 0}]
            q, w, x, y = book[sender][0]
            Q, W, X, Y = book[0][2]
            assert local[:8] == [(0, (q, 1)), (sender, (q, x)), (sender, (q, y)),
                                 (0, (q, w)), (sender, (Q, 1)), (0, (Q, X)),
                                 (0, (Q, Y)), (sender, (Q, W))]
            assert local[8:] == [(0, (a, sign)) for a, b, c, d in book[0][:2]
                                 for sign in (c, d, b)]


def test_preregistered_panels():
    rows = request.records()
    assert len(rows) == 4
    for index, row in enumerate(rows):
        level = index % 2
        old = challenge.records()[level]
        assert (row["first"], row["count"], row["level"]) == (
            52000000+index*100000, (1024, 4096)[level], level)
        assert len(bytes.fromhex(row["digest"])) == 32
        assert [hit[:2] for hit in row["hits"]] == [s[:2] for s in old["scores"]]
        total = len(row["hits"])*row["count"]
        assert sum(entry[3] for entry in row["counts"]) == total
        assert all(n > 0 and not errors for _, _, n, errors in row["hits"])
        matched = sum(n for a, b, c, n in row["counts"] if a in (0, 3))
        assert matched == sum(hit[2] for hit in row["hits"])
        assert sum(row["early"]) == 5*row["circuits"][2]
        assert 0 < sum(row["late"]) <= sum(row["early"])
        if index < 2:
            assert 0 < row["changed"] < total
            assert row["circuits"] == old["circuits"]
            assert row["early"] == old["early"] and row["late"] == old["late"]
            assert matched == challenge.report(old)["matched"]
        else:
            assert row["changed"] is None
            expected = (0, (1+sqrt(5))/18, 4/15, 0, sin(pi/5))
            for (_, lo, hi), target in zip(request.estimate(row), expected, strict=True):
                assert lo <= target <= hi
            assert all(request.estimate(row)[k][1] > 0 for k in (1, 2))


def test_the_orientation_is_needed():
    # Keep both answers intact and reverse the third question and its
    # orientation-sensitive signs. A reader of signed answers alone
    # cannot distinguish these books.
    for q in (0, network.opp[0]):
        y = 1 if q == 0 else -1
        book = [[[0, 1, 1, 1]], [[0, 1, 1, 1], [0, 1, 1, 1], [q, y, 1, y]]]
        hits = {(0, 1): [0, 0]}
        assert request.observe(book, hits, Counter()) == {1: y}
        assert loops.signed(book[1][2]) == 0
        assert hits[0, 1] == [1, int(y < 0)]
