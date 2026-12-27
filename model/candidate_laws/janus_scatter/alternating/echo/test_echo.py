from collections import Counter
import json
from itertools import product
from pathlib import Path

import pytest

from . import algebra, forecast, induction, trial
from ... import law, reader
from ...motion.chart import links


def load(name):
    return json.loads(Path(__file__).with_name(name+".json").read_text())


def test_induced_operation():
    a, b = load("induction")
    assert a["rule"] == "echo" and b["rule"] == "relay"
    for stage in ("train", "test"):
        assert a[stage]["openings"] == b[stage]["openings"]
    for row, start, misses in ((a, 0, 15004), (b, 2, 0)):
        train, test = row["train"], row["test"]
        assert train["contexts"] == test["contexts"] == 256
        assert train["examples"] == 6144 and test["examples"] == 92160
        assert test["errors"] == 0 and test["short_errors"] == misses
        assert train["differences"] == [0]*start+[128]*(8-start)
        for key in range(256):
            assert int(train["outputs"][key]) == (key >> start).bit_count() % 2
    for bad in ([0, 0], [1, 1]):
        with pytest.raises(ValueError):
            induction.learn([[1, 0]]*255+[bad])


@pytest.mark.parametrize("level", [0, 1])
def test_ordinary_books(level):
    near = law.network.levels()[level][0].across.tolist()
    wiring = reader.wiring(near)
    for service in load("induction"):
        rule = service["rule"]
        answers = service["train"]["outputs"]
        seed = (45500000, 45510000)[level]
        books = law.settle(level, seed, rule)
        for schedule in (1, 2):
            assert books == law.settle(level, seed, rule, order=schedule)
        data = law.turn.record(level, books)
        reader.turn.validate(data, level)
        for h, book in enumerate(data["books"]):
            for _, key, value in induction.observations(book, wiring[h]):
                assert int(answers[key]) == value


def test_recover_missing_input():
    # Unknown truth table. Flipping a recoverable coordinate must flip the
    # output. This leaves one arbitrary constant per connected component.
    # Uniform source-free records determine both constants.
    for memory in (False, True):
        dimensions = 8 if memory else 6
        free = 1 if memory else None
        queue = [0, 31] if memory else [0]
        answers = {x: x != 0 for x in queue}
        for key in queue:
            for j in range(dimensions):
                if j == free:
                    continue
                other = key ^ (1 << j)
                if other not in answers:
                    answers[other] = not answers[key]
                    queue.append(other)
                assert answers[other] != answers[key]
        assert len(answers) == 1 << dimensions
        assert answers[31 if memory else 7]
        assert all(v == k.bit_count() % 2 for k, v in answers.items())


def test_identification():
    near = law.network.levels()[1][0].across.tolist()
    catalogue = dict(forecast.archive(near))
    direct, angular = forecast.lookups(near, catalogue)
    assert len(catalogue) == 960
    assert {25, *near[25]} & {40, *near[40]} == {44}
    direct_data, repeated = (load("results")[k] for k in ("direct", "angular"))
    for data in (direct_data, repeated):
        assert data[0]["openings"] == data[1]["openings"]
    for i, rule in enumerate(forecast.RULES):
        assert direct_data[i]["count"] == 480
        assert repeated[i]["count"] == 128
        for j, h in enumerate(forecast.HOMES):
            counts = Counter(len(row) for row in direct[h].values() for case in row if case[0] == rule)
            assert counts == dict(direct_data[i]["alternatives"][j])
            assert counts[1] == (321, 268)[i]
            assert all(len(options) == 1 for options in direct[h].values()
                       if any(case[1] == 0 for case in options))
        for h, tag, observed, next_turn, a, b in repeated[i]["decoded"]:
            case = (rule, 0, tag)
            assert angular[h][observed] == [case]
            fields, path = catalogue[case]
            assert next_turn == (fields[10] >> h) & 1
            assert path[10:] == ((a,), (b,))
    assert [forecast.distinguish(near, catalogue, r) for r in (8, 9)] == [0, 160]
    assert 80*(5/8)**32 < 0.000024


def test_direct_and_directional_decoders():
    near = law.network.levels()[1][0].across.tolist()
    catalogue = dict(forecast.archive(near))
    direct, _ = forecast.lookups(near, catalogue)
    i, tag, seed, marks = next(trial.prepare(links(near)))
    for rule in forecast.RULES:
        case = (rule, i, tag)
        raw = law.settle(1, seed, rule, negatives=marks)
        books = law.turn.record(1, raw)["books"]
        trial.audit(books, near, reader.wiring(near), case, catalogue[case])
        for h in forecast.HOMES:
            # Drop every page, every later entry, the shared peer and all copies.
            index = near[h].index(44)
            cut = [(word[:1], [w[:1] if j != index else None for j, w in enumerate(heard)], [])
                   for word, heard, _ in books[h][:11]]
            assert direct[h][forecast.read(near, h, cut)] == [case]
    assert trial.infer([(1, -1, 0.5, -0.5)]*64) == 10
    for bad in ([(0,)]*64, [(1,), (-1,)]*32, [(0.8,)]*63):
        with pytest.raises(ValueError):
            trial.infer(bad)


def test_inverses_and_impulses():
    for level in (0, 1):
        near = law.network.levels()[level][0].across.tolist()
        rank, costs = algebra.inverse(near)
        assert rank == (16, 80)[level]
        assert costs == ({(35, 8): 60, (33, 6): 20} if level else {})
        for rows in algebra.response(near, len(near)):
            assert all(((rows[h] >> j) ^ (rows[j] >> h)) & 1 == 0
                       for h, j in product(range(len(near)), repeat=2))
        assert algebra.arrival(near, (5, 11)[level]) == (
            ({0: 320}, 80), ({0: 4160, 1: 240}, 2000))[level]
