from collections import Counter
from itertools import product
import json
from pathlib import Path

import pytest

from .. import law, order, panels, reader
from . import chart, trial


def atlas():
    return law.network.levels()[1][0].across.tolist()


def archive():
    return json.loads(Path(__file__).with_name("results.json").read_text())


def test_all_local_triples():
    near = atlas()
    edges = chart.links(near)
    assert sorted(edges) == list(range(240))
    assert all(edges[edges[x]] == x for x in range(240))
    for h, row in enumerate(near):
        for u in product((1, -1), repeat=3):
            arrival = [3*h+i for i, s in enumerate(u) if s < 0]
            for fixed in (False, True):
                expected = reader.permute(u, fixed)
                received = chart.advance(edges, arrival, fixed)
                for k, peer in enumerate(row):
                    target = 3*peer+near[peer].index(h)
                    assert (target in received) == (expected[k] == -1)


def test_meetings_and_windows():
    edges = chart.links(atlas())
    history = chart.track(edges, (1, 2))
    assert history[-1] == (13, 14)
    assert chart.track(edges, (1, 2), True)[-1] == (10, 14)
    assert chart.track(edges, (1,))[-1] == (10,)
    assert chart.track(edges, (2,))[-1] == (14,)
    assert chart.mask(history, range(80))[0] == chart.mask([()], range(80))[0]
    assert chart.mask(history, range(80))[-1] == 0
    assert all(chart.mask(history[1:-1], range(80)))
    alternative = chart.track(edges, (0, 2), fixed=True)
    assert alternative[1:] == history[1:]
    assert chart.mask(alternative, range(80)) == chart.mask(history, range(80))
    with pytest.raises(ValueError):
        chart.verdict({}, ())


def test_arrivals_from_full_books():
    near = atlas()
    edges = chart.links(near)
    schedule = list(chart.schedule(near, order.charts(near)))
    assert len({first for _, _, first in schedule if len(first) == 2}) == 660
    data = archive()
    for row in data["releases"]:
        for index, case in enumerate((0, 11, 12, 13)):
            seed, marks, first = schedule[case]
            books = law.settle(1, seed, row["rule"], order=case % 3, negatives=marks)
            result = law.turn.record(1, books)
            history = trial.read(near, result["books"])
            assert history == chart.track(edges, first, row["rule"] == "fixed")
            assert list(map(list, history)) == row["examples"][index]


def test_pairs_and_forecasts():
    near = atlas()
    edges = chart.links(near)
    data = archive()
    assert chart.periods(edges) == data["periods"]
    assert sum(r*n for r, _, n in data["periods"]) == 240*239//2
    groups = tuple(map(frozenset, panels.groups(80)))
    assert not groups[0] & groups[1]
    starts = [first for _, _, first in chart.schedule(near, order.charts(near))]
    for width, tables in chart.windows(edges, groups):
        if width == 5:
            for table in tables:
                for rule in (False, True):
                    prefixes = Counter()
                    for view, choices in table.items():
                        count = sum(r == rule for _, r, _ in choices)
                        assert count <= 1
                        if count:
                            prefixes[view[:4]] += 1
                    assert Counter(prefixes.values()) == {1: 28885, 2: 18}
        for fixed in (False, True):
            rows = [chart.track(edges, first, fixed) for first in starts]
            record, = (r for r in data["scores"] if r["width"] == width and r["fixed"] == fixed)
            for name in ("known", "either"):
                assert trial.forecasts(tables, groups, width, rows, fixed, name == "known") == record[name]


def test_one_calibration_bit_for_each_group():
    near = atlas()
    schedule = list(chart.schedule(near, order.charts(near)))
    seed, marks, first = schedule[5*14]
    assert seed == 44320070 and {v//3 for v in first} == {6}
    a, b = panels.groups(80)
    assert 24 in a and 7 in b
    for rule in ("scatter", "routed", "fixed"):
        books = law.settle(1, seed, rule, negatives=marks)
        frames = trial.read(near, law.turn.record(1, books)["books"])
        assert (chart.mask(frames[1:2], {24})[0] != 0) == (rule == "fixed")
        assert (chart.mask(frames[1:2], {7})[0] != 0) == (rule != "fixed")
