"""Audit hidden appointments, variable counters and both complement lists."""

from collections import defaultdict, Counter
import json

import pytest

from . import alignment, counter, law, panels, reader, trial


def test_constant_frames_have_every_assignment():
    report = ((1, 1, 1),)*4
    futures = {(report,)*6}
    reports = (report,)*3
    for single in (True, False):
        assert len(alignment.match(futures, reports, single)) == 20
    matches, answers = counter.predictions(futures, (1, 2, 3), (report[1:],)*3)
    assert len(matches) == 20 and len(answers) == 10
    with pytest.raises(ValueError, match="clock"):
        counter.predictions(futures, (0, 1, 2), reports)


def test_one_match_two_clock_answers():
    # The appointment reporters agree and the clock owner differs in a gap.
    path = tuple(((1, 1, 1), ((-1, 1)[i//4], (-1, 1)[(i//2) % 2], (-1, 1)[i % 2]),
                  (1, 1, 1), (1, 1, 1)) for i in range(6))
    second = list(path)
    second[1] = ((-1, 1, 1), *path[1][1:])
    reports = tuple(path[i][1:] for i in (0, 3, 5))
    matches, answers = counter.predictions({path, tuple(second)}, (1, 2, 3), reports)
    assert matches == {(0, 3, 5)}
    assert answers == {(3, 2), (4, 2)}
    assert alignment.consistent((0, 3, 5), (7, 10, 12))
    assert not alignment.consistent((0, 3, 5), (7, 11, 13))


def test_witnesses_and_blinded_forecast():
    data = law.turn.record(1, law.settle(1, counter.FIRST, order=1))
    near, books = data["near"], data["books"]
    a, b = panels.groups(80)
    assert counter.witnesses(near, a) == (76, 48, 56)
    assert counter.witnesses(near, b) == (70, 33, 64)
    edges = reader.wiring(near)
    # Copy only the needed receipts before making predictions.
    left = {h: {r: (None, books[h][r][1], None) for r in range(2, 7)} for h in a}
    frames = panels.recover(near, alignment.fragment(left, edges, a, 6))
    future = alignment.forecast(frames, edges, b, False, 12)
    indices = tuple(b.index(h) for h in (70, 33, 64))
    reports, times, ticks = alignment.appointments(books, edges, b)
    messages = tuple(tuple(row[j] for j in indices) for row in reports)
    slots, pairs = counter.predictions(future, indices, messages)
    assert tuple(t-7 for t in times) in slots
    assert (ticks[1]-ticks[0], ticks[2]-ticks[1]) in pairs
    counts = [defaultdict(Counter) for _ in range(2)]
    alignment.compare(data, "scatter", counts)
    assert all(c["group_clock"]["count_yes"] == 1 for c in counts)


def test_all_released_directions():
    data = json.loads((trial.HERE / "alignment.json").read_text())
    assert [r["both"] for r in data["runs"]] == [11, 256, 358, 512]
    assert [r["edge"] for r in data["twins"]] == [[3, 4], [1, 6], [12, 16], [5, 25]]
    for row in data["runs"]:
        for g in row["groups"]:
            for name in ("frames", "three", "finals"):
                assert sum(n for k, n in g[name]) == row["count"]
            if row["level"]:
                assert g["group_matches"] == [[1, row["count"]]]
                assert dict(g["group_clock"])["count_yes"] == row["count"]
    follow = json.loads((trial.HERE / "counter.json").read_text())
    for arm, exact, different in zip(follow, ((254, 248), (251, 251)),
                                     ((189, 197), (213, 202)), strict=True):
        assert (arm["first"], arm["count"]) == (counter.FIRST, counter.COUNT)
        for (c, wrong), single, fail in zip(arm["groups"], exact, different, strict=True):
            assert c["pairs_1"] == single and c["unique_nonaffine"] == fail
            assert sum(v for k, v in c.items() if k.startswith("pairs_")) == counter.COUNT
            assert wrong == {"no_frame": counter.COUNT}
