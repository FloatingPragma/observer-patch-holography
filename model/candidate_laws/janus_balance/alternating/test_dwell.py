"""Verify the stopping calculation under every binary decision at the first tick."""

from itertools import product
import json
from math import comb
from pathlib import Path

import numpy as np
import pytest

from . import dwell, dwell_reader as reader, dwell_trial as replay, wait_reader


def test_replay_and_intervals():
    receipt = json.loads(Path(__file__).with_name("dwell.json").read_text(encoding="utf-8"))
    counts = replay.Counter()
    assert [replay.collect(level, counts) for level in (0, 1)] == receipt
    assert counts.total() == 20480
    early, late = reader.summary(counts)
    for n, mean, target, radius in (early, late):
        assert n > 0
        assert np.all(abs(mean-target) < radius)
    assert np.all((early[1]+early[3])[1:] < (late[1]-late[3])[1:])


def test_wrong_mark_or_booking_fails():
    books = dwell.settle(0, 751)
    with pytest.raises(ValueError):
        replay.inspect(0, 752, books, replay.Counter())
    page = books[0][0]
    slot = replay.audit.shells(0)[0][0].index(replay.odds.partners(0)[0])
    word = list(page.reply)
    word[slot] = word[slot]._replace(q=3)
    damaged = (page._replace(reply=tuple(word)), *books[0][1:])
    with pytest.raises(ValueError):
        replay.inspect(0, 751, (damaged, *books[1:]), replay.Counter())


def test_all_count_pairs_and_bounded_stopping_rules():
    p, t = reader.P, reader.T
    model = wait_reader.columns(4)[0]
    conditional = model @ reader.scores() @ model[:3].T
    for a, b in product(range(5), range(3)):
        gap = (a-b)/p
        square = ((a-b)**2-(1-p)*(a+b))/p**2
        exponent = (1+(t-1)/p)**a * (1+(1/t-1)/p)**b
        np.testing.assert_allclose(conditional[:, a, b],
                                   (a/p, gap, exponent, square-4*gap+4), atol=1e-11)

    # Expose both potential ticks even if the second will never be read.
    # A decision is a function of the first tick, or the clock never starts.
    for travel in range(5):
        strategies = [None]
        if travel <= 2:
            strategies += list(product((0, 1), repeat=2))
        elif travel == 3:
            strategies += [(0, 0)]
        for decision in strategies:
            result = np.zeros(4)
            for x, y in product((0, 1), repeat=2):
                size = 0 if decision is None else 1+decision[x]
                b = sum((x, y)[:size])
                weight = p**(x+y)*(1-p)**(2-x-y)
                n = travel+size
                for a in range(n+1):
                    prob = comb(n, a)*p**a*(1-p)**(n-a)
                    result += weight*prob*conditional[:, a, b]
            np.testing.assert_allclose(result[1:], (travel, t**travel, (travel-2)**2),
                                       atol=1e-11)
