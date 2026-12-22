"""Exercise the changing-hand statistics without simulator labels."""

from copy import deepcopy
from math import log

import numpy as np
import pytest

from . import flight, fork_audit, fork_bounds as bounds, fork_native
from . import fork_repeat


@pytest.mark.parametrize("name", flight.LAWS)
def test_native_replay_and_listener(name):
    for i, code in enumerate(fork_native.trial.CODES):
        info, rows = fork_native.release(
            (None, (name, code, (-1) ** i, -1, 261158100 + i))
        )
        assert fork_audit.check(info, rows) == len(rows)
        free = rows[info["booked"] :]
        sparse = [
            [r[0]] + [None] * 5 + [[w[:3] for w in r[6] if w[1] == 6]] for r in free
        ]
        assert bounds.marks(free) == bounds.marks(sparse)
        bad = deepcopy(rows)
        bad[-1][6][0][2] = "waived"
        with pytest.raises(AssertionError):
            fork_audit.check(info, bad)


def test_ties_and_competing_hazards():
    assert bounds.classify([("load",)])["estimate"] == [None, None]
    assert bounds.classify([("face",)])["estimate"] == [None, 1]
    assert bounds.classify([("face",) + ("load",) * 7] * 200)["estimate"] == [1, 0]
    assert bounds.classify([("face", "load")] * 200)["estimate"] == [2, 0]
    with pytest.raises(ValueError):
        bounds.classify([("reserve",)])
    a, b = bounds.HIGH / 6, bounds.LOW / 3
    assert a < b
    # Conditional mean of each evidence factor at every admissible rate.
    for p in np.linspace(bounds.LOW, bounds.HIGH, 50):
        assert p / 6 * b / a + (1 - p / 6) * (1 - b) / (1 - a) <= 1 + 1e-14
        assert p / 3 * a / b + (1 - p / 3) * (1 - a) / (1 - b) <= 1 + 1e-14
        assert (1 - p**4 / 3) / (1 - bounds.LOW**4 / 3) <= 1 + 1e-14
    assert bounds.LIMIT == log(6400)


@pytest.mark.parametrize("k,f", [(1, 0), (2, 0), (1, 1)])
def test_turn_limits_include_both_extremes(k, f):
    lo, hi = bounds.returns(k, f)
    for back in (bounds.LOW, bounds.HIGH):
        for other in (bounds.LOW, bounds.HIGH):
            for face in (bounds.LOW, bounds.HIGH):
                frac = back / (back + (k - 1) * other + f * 25 * face**4 / 13)
                assert lo - 1e-14 <= frac <= hi + 1e-14


def test_hold_reader_and_distinct_panels():
    yes = [["readiness", h, "ready"] for h in (0, 6)]
    wait = [["readiness", 0, "wait"], yes[1]]
    row = ["load", None, 1, [0, 6], None, None, yes, None]
    opposite = [*row[:2], 0, *row[3:]]
    other = [*row[:3], [6, 15], *row[4:]]
    silent = [*row[:6], wait, None]
    assert fork_repeat.idle([row, opposite, other, silent, row]) == 2
    names = [s for *_, s in fork_native.designs()]
    for stage in fork_repeat.STAGES:
        names.extend(s for *_, s in fork_repeat.designs(stage))
    assert len(set(names)) == len(names)


@pytest.mark.parametrize("name,code", fork_repeat.TARGETS)
def test_hold_ballot_with_default_hand(name, code):
    seen = 0
    for i in range(8):
        info, rows = fork_native.release((None, (name, code, -1, -1, 261155000 + i)))
        free = rows[info["booked"] :]
        for r in free:
            if r[0] == "load" and r[3] == [0, 6] and r[-1] == "odd":
                assert r[4][0] == [1, 0]
                assert r[5][0] == ([1, 0] if r[2] else [0, 1])
                assert fork_repeat.idle([r]) == int(r[4][0] == r[5][0])
                seen += 1
    assert seen > 0
