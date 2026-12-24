"""Recheck the authored words, reciprocal responses, and a competing range rule."""

import json
from itertools import product
import pytest
from . import trial, reader, law

DATA = json.loads(trial.RECORD.read_text(encoding="utf-8"))


@pytest.mark.parametrize("level", [0, 1])
def test_complete(level):
    assert trial.ordinary(level) == DATA[f"ordinary{level}"]
    measurements = trial.releases(level)
    assert measurements == DATA[f"releases{level}"]
    counts = measurements["scores"]
    assert counts["miss"] == counts["early"] == 0
    assert counts["late"] + counts["overdue"] == counts["even"]
    assert counts["second_missing"] == 0
    if level:
        assert counts["chosen"] == 0 and counts["immediate"] > 0 and counts["swap"] > 0
    else:
        assert "chosen" not in counts


def test_alternate_schedules():
    for level in (0, 1):
        for inputs in ({}, dict(opening=1, launch=16)):
            books = [
                law.settle(level, 14575000 + level, order=i, **inputs) for i in range(3)
            ]
            assert books[0] == books[1] == books[2]
            trial.check(books[0], trial.neighbours(level))
    response = trial.cycle()
    assert response == DATA["cycle"]
    assert response["scores"] == dict(previous=[True] * 4, following=[True] * 4)


def test_openings():
    near = [[i for i in range(4) if j != i] for j in range(4)]
    cases = {}
    for u, v in product(range(16), repeat=2):
        history = (v,) + reader.predict(near, u, v, 3)
        cases.setdefault(history, set()).add(u)
    for prefix, options in cases.items():
        guess = reader.recover(near, prefix)
        if guess is None:
            assert len(options) > 2
        else:
            assert {guess, guess ^ 15} == options
    with pytest.raises(ValueError):
        reader.recover(near, (0, 1))


@pytest.mark.parametrize("level", [0, 1])
def test_probe_on_two_backgrounds(level):
    record = trial.launch_contrast(level)
    assert record == DATA["launch_contrast" + str(level)]
    plain, busy, mark, both = record["scores"]["flips"]
    assert plain == busy > 0 and mark == both > 0
    assert record["scores"]["first_difference"] == 6
