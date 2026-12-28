"""Independent checks for the experimental memory law and its controls."""

import json
from fractions import Fraction as F
from itertools import product
from math import comb

import numpy as np
import pytest

from ..level_indexed_repair import Settlement, prepare
from .chart import chart, modes
from .experiment import PATCHES, RESULTS, links, trial
from .flight import forecast, prepare_probe, split
from .phase import certificate, expected, observe, sequence
from .replay import locations, solve
from .response import RECEIPT, response
from .sector import challenge, invert
from .service import Reader, run


def test_on_held_initial_ticket():
    relay = Reader()
    for door, value in [(0, 1), (1, 0), (2, None)]:
        relay.receive(door, None if value is None else F(value))
    assert relay.pay(0) is None
    relay.receive(2, F(0))
    assert [relay.pay(i) for i in range(3)] == [F(2, 3), F(-1, 3), F(-1, 3)]
    assert relay.pay(1) is None
    assert relay.clock == 4


@pytest.mark.parametrize("stock", [1, 2, 4])
@pytest.mark.parametrize("keep", [False, True])
def test_direct_against_books(stock, keep):
    a = prepare(1, stock=stock, seed=87, reverse_priority=True)
    opening = {int(h): int(h) % 5 - 2 for h in np.flatnonzero(a.active) if h % 2 == 0}
    b = Settlement(a)
    recorded = run(b, opening, keep=keep)
    books = {int(h): b.words(h).tobytes() for h in np.flatnonzero(a.active)}
    adj = a.near.tolist()
    index = locations(adj, a.priority.tolist(), books)
    assert recorded == solve(adj, books, index, opening, keep=keep)
    assert bool(recorded) == (stock > 1)
    if stock > 1:
        u, v, _ = next(iter(recorded))
        altered = bytearray(books[u])
        k = next(i for i, word in enumerate(altered) if (word & 7) == adj[u].index(v))
        altered[k] ^= 8
        with pytest.raises(AssertionError):
            locations(adj, a.priority.tolist(), {**books, u: bytes(altered)})


def test_one_complete_panel_against_saved_digest():
    receipt = json.loads(RESULTS.read_text(encoding="utf-8"))[0]
    info, hashes = trial(*PATCHES[0], stock=4, reverse=False)
    assert hashes == receipt.pop("runs")[0]
    assert info == receipt


def test_same_reference_triplets_at_different_credits():
    values = []
    for stock, credits in ((4, [3, 6, 9]), (2, [4, 9, 16])):
        a = prepare(4, stock=stock)
        adj = a.near.tolist()
        pos = chart(adj, 916, 9)
        d = links(run(Settlement(a), prepare_probe(pos)))
        triples = list(zip(*(d[u, 1011][:3] for u in adj[1011])))
        assert [max(t for _, t, _ in row) for row in triples] == credits
        values.append([[q for _, _, q in row] for row in triples])
    assert values[0] == values[1]


def test_first_doors_with_two_compatible_clocks_and_one_failure():
    observed = response(PATCHES[2], 1477, 2, True)
    assert observed[4:7] == (343, 329, "1011,919")
    assert (
        "\t".join(map(str, observed))
        in RECEIPT.read_text(encoding="utf-8").splitlines()
    )


def test_alias_and_bound():
    certificate(8)
    assert expected(6)[0] == expected(0)[0]
    assert expected(6)[1] != expected(0)[1]
    readings = list(zip(sequence(F(1, 2), 10), sequence(F(5, 9), 10)))
    assert observe(readings[:2], readings[6:8]) == expected(6)


def test_linear_recovery_and_precision():
    # The contact at each tip (x,y) faces the other two in the positive directions.
    for i, j in product(range(6), repeat=2):
        c = [modes(p) for p in [(i, j), (i + 1, j), (i, j + 1)]]
        for errors in product((-1, 1), repeat=3):
            values = [a * F(5) + b * F(7) + e for (a, b), e in zip(c, errors)]
            (alpha, beta), residual = split(values, c)
            assert abs(alpha - 5) <= 2 and abs(beta - 7) <= 3
            assert abs(residual) <= 6
    assert 6 * 9**7 < 2**26


def test_third_record_can_break_a_prediction():
    a = prepare(3, stock=2)
    adj = a.near.tolist()
    pos = chart(adj, 766, 5)
    case = (2, 1, -1)
    d = links(run(Settlement(a), prepare_probe(pos, case)))
    result = forecast(d, adj, 766, pos, 5, True)
    assert result[2][0] == case and result[-1]
    s, t, q = d[766, 761][3]
    d[766, 761][3] = (s, t, q + 1)
    changed = forecast(d, adj, 766, pos, 5, True)
    assert changed[:3] == result[:3] and not changed[-1]


def test_tomography_rank():
    def fronts(s, d):
        return [
            sum(comb(8 - d, a - j) * x for a, x in enumerate(s, 1) if a >= j)
            for j in range(d + 1)
        ]

    for i in range(7):
        unit = tuple(int(i == j) for j in range(7))
        assert invert(fronts(unit, 6)) == unit
    hidden = [(-1) ** a * a * (8 - a) for a in range(1, 8)]
    for depth in range(6):
        assert not any(fronts(hidden, depth))


@pytest.mark.parametrize("level,root,radius", PATCHES[2:])
def test_collision_and_separation(level, root, radius):
    a = prepare(level, stock=2, reverse_priority=True)
    adj = a.near.tolist()
    pos = chart(adj, root, radius)

    def deliver(_case, opening):
        return links(run(Settlement(a), opening))

    challenge(deliver, adj, root, pos, radius)
