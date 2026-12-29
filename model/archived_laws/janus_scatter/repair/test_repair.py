"""Audit the observer interface separately from book generation."""

from fractions import Fraction
from itertools import product
import json
from math import fsum, log, sqrt
from random import Random

import pytest

from ...janus import law as janus
from .. import law, reader
from . import dates, trial, walk


PORTS = tuple(range(12))


def test_counter_and_probe_orientation():
    class Script:
        def __init__(self, path):
            self.path = iter(path)

        def randrange(self, n):
            assert n == 3
            return next(self.path)

    assert not walk.mark(Script([1]))
    assert not walk.mark(Script([2, 1, 1]))
    assert walk.mark(Script([2, 1, 0]))
    on = (sqrt(5)-1)/4
    for p, q in product(PORTS, repeat=2):
        for y in (-1, 1):
            values = []
            for u in PORTS:
                # The two orientations of a probe axis give one verdict.
                z = u if law.network.side(q, u) == y else law.network.opp[u]
                a, b = janus.reports(p, q, z)
                assert b == y
                mass = on/2 if janus.aligned(q, u) else (1-on)/10
                values.append(a*b*mass)
            assert fsum(values) == pytest.approx(reader.turn.dot(p, q))


def test_every_mask_and_product():
    for labels, shift in product(product((-1, 1), repeat=3), (-1, 1)):
        votes = []
        for mask in product((-1, 1), repeat=3):
            seconds = tuple(labels[(i-shift) % 3]*mask[i-2]*mask[i-1] for i in range(3))
            word = (shift, *(7 if x > 0 else 4 for pair in zip(mask, seconds, strict=True)
                             for x in pair))
            assert reader.labels(word) == labels
            votes.append(1 if sum(seconds) > 0 else -1)
        x, y, z = labels
        assert Fraction(sum(votes), 8) == Fraction(-x*y*z, 2)


@pytest.mark.parametrize("level", [0, 1])
def test_schedules_and_extraction(level):
    start = path = None
    for rule in trial.RULES:
        results = [law.turn.record(level, law.settle(level, 321, rule, order=o)) for o in range(3)]
        data = results[0]
        assert all(r == data for r in results[1:])
        reader.turn.validate(data)
        books, near = data["books"], data["near"]
        steps = list(reader.audit(data, rule))
        if start is None:
            start = [b[0][0] for b in books]
            path = steps
        assert start == [b[0][0] for b in books]
        assert path == steps
        if rule != "routed":
            continue
        forecasts = dates.forecast(dates.openings(books[0], len(books)), reader.wiring(near),
                                   len(books[0])-2)
        for r, row in enumerate(forecasts, 2):
            for h, book in enumerate(books):
                x, y, z = steps[r-2][2][h]
                assert row[h] == x*y*z
                _, first = dates.strip(near, h, book[r])
                assert first == tuple(reader.turn.first_pages(near, books, h, r))
        with pytest.raises(ValueError):
            dates.openings(books[0][:1], len(books))
        with pytest.raises(ValueError):
            dates.openings([*books[0], books[0][0]], len(books))


def test_stripped_likelihood():
    # Compute the normalized signed distributions directly from the
    # two alternatives for the local route.
    from math import prod
    rng = Random(231)
    for _ in range(60):
        p = tuple(rng.choice(PORTS) for _ in range(3))
        scores = []
        for x in product(PORTS, repeat=3):
            a, b = [prod((1+reader.turn.dot(p[(k-d) % 3], x[k]))/12 for k in range(3))
                    for d in (1, -1)]
            if a+b:
                scores.append((x, a, b))
        assert fsum(a for _, a, _ in scores) == pytest.approx(1)
        assert fsum(b for _, _, b in scores) == pytest.approx(1)
        x, a, b = rng.choice(scores)
        plus, minus = dates.scores({0: (p, x)}, [(1,), (-1,)])
        assert plus-minus == pytest.approx(log((a+3*b)/(3*a+b)))
    assert dates.unique([1, 3, 3]) is None
    assert dates.unique([1, 3, 3-1e-12]) is None
    assert dates.unique([1, 3, 2]) == 1


def test_released_observer_comparisons():
    rows = json.loads((trial.HERE / "results.json").read_text())
    assert len(rows) == 6
    n = 0
    for level, seed, count in trial.SERIES:
        group = [r for r in rows if r["level"] == level]
        assert [r["rule"] for r in group] == list(trial.RULES)
        assert len({r["digest"] for r in group}) == 3
        assert len({(r["start"], r["transport"]) for r in group}) == 1
        for row in group:
            assert (row["first"], row["count"]) == (seed, count)
            gap, width, retained, route, radius, _ = trial.estimate(row)
            assert row["repeat"]["own_axis"][0] == 0
            expected = (sqrt(5)-1)/(8*sqrt(5)) if row["rule"] == "scatter" else 0
            assert abs(gap-expected) <= width
            eta = reader.turn.ETA if row["rule"] == "scatter" else 0
            predicted = 0 if row["rule"] == "routed" else (1-eta**2)/(2*sqrt(5))
            assert abs(route-predicted) <= radius
            assert retained > 0
        test = group[-1]["dates"]
        leads = list(dates.leads(test))
        n += len(leads)
        assert min(leads) > log(5120)
        size = (4, 10)[level]
        assert len(test["scores"]) == 2
        for totals in test["scores"]:
            assert len(totals) == size and totals[0][0] == totals[0][-1]
            assert all(len(r) == size+1 for r in totals)
        for table in test["counts"]:
            assert len(table) == size
            for a, ta, b, tb, pooled, tp, both in table:
                assert max(0, a+b-count) <= both <= min(a, b)
                assert both <= pooled and max(a+ta, b+tb, pooled+tp) <= count
        matched, crossed = test["counts"]
        assert sum(r[4] for r in matched) > sum(r[4] for r in crossed)
    assert n == 256
