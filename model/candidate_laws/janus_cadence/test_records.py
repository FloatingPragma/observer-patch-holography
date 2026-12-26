"""Check exact page and journal digests from complete settlements."""

import json
import pytest

from . import delay, law, trial

DATA = json.loads(trial.RECORD.read_text(encoding="utf-8"))


@pytest.mark.parametrize("arm", trial.ARMS)
def test_clocks(arm):
    result = trial.clocks(arm)
    assert result == DATA["clocks"][arm]
    for home, score in result["scores"].items():
        accepted = score["rate_1"] + score["rate_2"]
        assert accepted + score["quiet"] + score["invalid"] == 32
        if arm == "free":
            assert score["four_errors"] and score["five_errors"]
            continue
        slow = home == "0" and arm != "plain"
        assert score["rate_2" if slow else "rate_1"] == accepted
        assert score["four_active"] > 0 and not score["invalid"]
        assert score["five_errors"] == 0
        if arm == "C" and slow:
            assert score["four_errors"] > 0
        else:
            assert score["four_errors"] == 0
            assert bool(score["unchanged_errors"]) == slow


def test_small_and_schedules():
    assert trial.small() == DATA["small"]
    for level, seed in ((0, 14709000), (1, 14701000)):
        records = [law.settle(level, seed, order=i) for i in range(3)]
        assert records[0] == records[1] == records[2]
        trial.check(records[0], trial.neighbours(level))
    with pytest.raises(ValueError):
        law.settle(0, 0, detector=(1, 0))


def test_active():
    for arm, first in (("A", 5), ("B", 3)):
        result = trial.active(arm)
        assert result == DATA["active"][arm]
        for score in result["scores"].values():
            assert score["first"] == [first, first + 1]
            assert score["empty"] == ["0" * 11] * 3


def test_wait():
    result = delay.collect()
    assert result == json.loads(delay.RECORD.read_text(encoding="utf-8"))
    assert result["scores"] == dict(identified=12, later_bits=12, unresolved=4)
    for wait in range(1, 9):
        for p, shape in delay.SHAPES.items():
            n = 2*p + wait
            response = ("0" * n + shape)[:11]
            if n < 11:
                fits = delay.read("0" * len(response), response)
                assert (p, wait) in fits
                assert len(fits) == (1 if n <= 7 else 2)
            else:
                with pytest.raises(ValueError):
                    delay.read("0" * 11, response)
