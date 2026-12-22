"""Exercise the readers separately from the classification of the ledger."""

from copy import deepcopy

import numpy as np
import pytest

from . import (
    echo_clocks,
    flight,
    fork_clock as clock,
    fork_read,
    fork_replay,
    fork_trial,
)


@pytest.mark.parametrize("name", flight.LAWS)
def test_replay_and_privacy(name):
    for i, code in enumerate(fork_trial.CODES):
        sample = (name, code, (-1) ** i, -1, 261126010 + i)
        info, rows = fork_trial.release((None, sample))
        assert fork_replay.check(info, rows) == len(rows)
        free = rows[info["booked"] :]
        redacted = [
            [None] * 6 + [[x for x in row[6] if x[:2] == ["readiness", 6]]]
            for row in free
        ]
        bits = clock.local_ticks(redacted)
        assert bits == clock.local_ticks(free)
        view = fork_read.read(free)
        assert (len(bits), sum(bits)) == (view["questions"], view["ticks"])
        damaged = deepcopy(rows)
        damaged[-1][5][1][0] += 1
        with pytest.raises(AssertionError):
            fork_replay.check(info, damaged)
        damaged = deepcopy(rows)
        damaged[0][6][0][2] = "invalid"
        with pytest.raises(AssertionError):
            fork_replay.check(info, damaged)


@pytest.mark.parametrize("setting", clock.CLASSES)
def test_identification_and_reflection(setting):
    p = echo_clocks.P
    size = 10000
    totals = {}
    forward = 0
    for sign in (-1, 1):
        h, probs = clock.rates(p, setting, sign)
        assert sum(probs) == pytest.approx(1)
        totals[sign] = [size, round(size / h)]
        forward += probs[1]
    result, gap = clock.guess(p, totals)
    assert gap > 0 and result == setting
    assert 2 * forward == pytest.approx(sum(setting[:2]) - 2)
    assert clock.guess(p, {-s: t for s, t in totals.items()})[0] == (
        setting[1],
        setting[0],
        -setting[2],
    )


def test_clock_controls():
    assert fork_read.exact_tail(10, 10, [1, 1]) == 1
    assert fork_read.exact_tail(9, 10, [1, 1]) == 0
    assert fork_read.exact_tail(8, 10, [0.76, 0.81]) == 1
    for p in (0.2, 0.5, 0.75):
        v = fork_read.exact_tail(2, 10, [p, p])
        assert v <= fork_read.exact_tail(2, 10, [p - 0.1, p + 0.1])
    with pytest.raises(ValueError):
        clock.forecast([("test", "A", 1, (False,))])


def test_rates_on_every_face():
    p = echo_clocks.P
    for code in fork_trial.ROUTES:
        (k0, f0), (k1, f1) = (fork_read.shape(code, s) for s in (-1, 1))
        m = sum(6 in pair for pair in zip(code, code[1:]))
        rho = (k0, k1, f1 - f0)
        assert rho in clock.CLASSES
        assert k0 + k1 - 2 == m
        forward = sum(clock.rates(p, rho, s)[1][1] for s in (-1, 1))
        assert np.isclose(2 * forward, m)
