"""Check finite local clocks on the full equal-opening launch space."""

import json
import pytest

from . import clock, law, reader, trial, recovery


@pytest.mark.parametrize("label,experiment,seed", trial.TIMING)
def test_timing(label, experiment, seed):
    record = json.loads(trial.RECORD.read_text(encoding="utf-8"))
    assert experiment(trial.Batch(1, seed)) == record[label]


@pytest.mark.parametrize("lag", [None, 0, 1])
def test_ready_order(lag):
    def run(order):
        return law.settle(
            1,
            14609001,
            opening=0,
            launch=(1, 1 ^ clock.CENTRES),
            reflector=1,
            dwell=lag,
            order=order,
        )

    books = run(0)
    trial.check(books, trial.neighbours(1))
    assert books == run(1) == run(2)


def test_local_polynomials():
    near = trial.neighbours(1)
    fast, stored = reader.transfer(near, 0)
    assert not any(stored)
    coverage = 0
    for i in range(80):
        x = 1 << i
        series = (x,) + reader.free(near, 0, x, 10)
        direct = tuple(clock.project(near, y) for y in series[:4])
        first = direct[0]
        step = reader.apply(fast, first)
        coverage |= step
        assert reader.apply(fast, step) == 0
        assert direct == (first, first ^ step, first ^ step, first)
        for h in range(80):
            word = clock.local(series, h)
            assert clock.filtered(word) == clock.local(direct, h)
            assert recovery.last_two(word[:9]) == word[9:]
    assert coverage == (1 << 80) - 1
    with pytest.raises(ValueError):
        recovery.last_two((0,) * 8)


def test_direct_clock():
    near = trial.neighbours(1)
    fast, _ = reader.transfer(near, 0)
    assert clock.CENTRES.bit_count() == 20
    assert all((row & clock.CENTRES).bit_count() == 1 for row in fast)
    series = (clock.CENTRES,) + reader.free(near, 0, clock.CENTRES, 10)
    for h in range(80):
        assert clock.ticks(clock.local(series, h)) == (0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5)
