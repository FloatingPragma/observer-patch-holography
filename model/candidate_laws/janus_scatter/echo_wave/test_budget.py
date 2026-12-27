"""Cross the two entropy budgets and test the planned family on saved counts."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import log, prod, sqrt
from pathlib import Path

import numpy as np
import pytest

from ...janus.fields.transit.erasure import contacts
from .budget import first, words
from .budget_panel import check_senders, sender_signs
from .detector import opposite, unpack
from .law import settle
from .panel import received


def test_two_budgets():
    # Weight units of 1/160. Each triple and each pair of second signs
    # are fair, with conditional weights 2 and 3 for failure and success.
    coarse, fine, transmission = Counter(), Counter(), Counter()
    for signs in product((-1, 1), repeat=3):
        for a, b in product((-1, 1), repeat=2):
            for failed, weight in ((True, 2), (False, 3)):
                g = 0 if failed and a == b else a
                dest = tuple(-s for s in signs) if not g else signs[-g:]+signs[:-g]
                key, full = words(g, signs[0], dest[1], dest[2], a)
                coarse[int(key)] += weight
                fine[int(full)] += weight
                assert (prod(signs)*prod(dest) == 1) == bool(g)
                transmission[a != b, bool(g)] += weight
    assert [coarse[i] for i in range(16)] == [4]*8+[16]*8
    assert [fine[i] for i in range(24)] == [2]*16+[16]*8
    assert transmission == {(False, False): 32, (False, True): 48, (True, True): 80}
    for counts, rate, ceiling in ((coarse, 2, 40), (fine, 3, 80)):
        assert sum(counts.values()) == 160
        for word, weight in counts.items():
            crossed = word >= len(counts)-8
            assert Fraction(weight, 160) == Fraction(2**(rate*crossed), ceiling)


@pytest.mark.parametrize("reverse", (True, False))
def test_local_access(reverse):
    near = contacts(20)
    edge = opposite(near)
    books = settle(0, 54399998, reverse=reverse)
    check_senders(books, near)
    raw = np.frombuffer(received(books, near), dtype="u1").reshape(1, 60, 48)
    pages = unpack(raw, edge)
    _, _, _, routes, products = first(pages, edge, reverse)
    for h, row in enumerate(near):
        history = books[row[0]]
        x, y = sender_signs(history, near, h)
        fresh = history[2].reply[1+near[row[0]].index(h)].w
        assert list(products[0, h]) == [x[0]*y[0], x[0]*fresh]
        assert prod(x)*prod(y) == (-1 if reverse and routes[0, h] == 0 else 1)


def test_budget_readings():
    row = json.loads(Path(__file__).with_name("budget.json").read_text())
    size = 20*row["count"]
    assert size == 20480

    def width(n):
        return sqrt(log(10200)/(2*n))

    for name, split in (("coarse", 8), ("fine", 16)):
        counts = row[name]
        assert len(counts) == split+8 and sum(counts) == size
        for i, count in enumerate(counts):
            predicted = .2/split if i < split else .1
            assert abs(count/size-predicted) < width(size)
    same, changed = row["groups"]
    assert not same["changed"] and changed["changed"]
    assert same["count"]+changed["count"] == size
    assert abs(changed["count"]/size-.5) < width(size)
    assert sum(row["coarse"][8:]) == sum(row["fine"][16:]) == same["turns"]+changed["turns"]
    for group, p in ((same, .6), (changed, 1)):
        n = group["count"]
        assert abs(group["turns"]/n-p) < width(n)
        if p == 1:
            assert group["turns"] == n
        for arm, polarity in (("reverse", -1), ("positive", 1)):
            for total, gain in zip(group[arm], (1, 1/sqrt(5)), strict=True):
                assert abs(total/n-polarity*(1-p)*gain) < 2*width(n)
