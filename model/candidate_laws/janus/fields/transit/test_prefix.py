"""Cross-check the optical order, its negative control and the walk certificates."""
from fractions import Fraction as F
import json
import os
from pathlib import Path

import numpy as np
import pytest

from . import balance, prefix, reader, switch


def records(name):
    return [json.loads(row) for row in Path(__file__).with_name(name).read_text().splitlines()]


@pytest.fixture(params=list(zip(records("results.jsonl"), records("prefix.jsonl"), strict=True)),
                ids=["twenty", "eighty"])
def panel(request):
    chart, result = request.param
    return chart["chart"], result


def test_equality_and_control(panel):
    chart, result = panel
    n = len(chart)
    logs = reader.first_arrivals(chart)
    size = len(logs[0])+3
    target = prefix.closure(chart, size)
    assert target.size == result["event_pairs"]
    assert int(target.sum())-len(target) == result["strict"]
    for base in (6, 600):
        first, cone = prefix.forecast(chart, base)
        assert np.array_equal(target, cone)
        assert first.size == result["pages"]
        assert prefix.check(chart, first).items() <= result.items()
        # Constant late speed. Keep the candidate labels, remove the switch.
        times = switch.marks(size-4, base)
        for h in range(n):
            for recipient in chart[h][:2]:
                assert times[2]+base < times[3]
                assert not target[h*size+2, recipient*size+3]


def test_walks_against_arrow_closure(panel):
    chart, result = panel
    n = len(chart)
    size = len(reader.first_arrivals(chart)[0])+3
    target = prefix.closure(chart, size)
    # Verify the actual premises and cancellation with independent formal
    # variables for every home event and every ordered contact.
    coeff = np.zeros((n, n), dtype=int)
    label = np.zeros(n*size, dtype=int)
    rows = balance.BALANCES[n]
    for path, z, back in rows:
        h = path[0]
        a = h*size + chart[h].index(z)
        b = path[-1]*size + len(back)+2
        assert not target[a, b] and target[a, b+1]
        label[a] += 1
        label[b] -= 1
        for i, j in zip(path, path[1:]):
            coeff[i, j] += 1
        for i, j, p, q in [(h, z, a, z*size+3)]+[
                (i, j, i*size+3+t, j*size+4+t)
                for t, (i, j) in enumerate(zip(back, back[1:]))]:
            assert target[p, q]
            coeff[i, j] -= 1
            label[p] -= 1
            label[q] += 1
    assert len(rows) == result["directed"]
    assert not label.any() and not coeff.any()
    with pytest.raises(AssertionError):
        balance.verify(chart, rows[:-1])
    for h, k, j, m in balance.ring(chart):
        assert not target[h*size+k-1, j*size+m+3]


def test_uniform_marks(panel):
    chart, _ = panel
    n = len(chart)
    size = len(reader.first_arrivals(chart)[0])+3
    target = prefix.closure(chart, size)
    # Check every premise of the one-change exclusion against the closure.
    for h, row in enumerate(chart):
        for j in row:
            assert not target[h*size, j*size+2]
            assert target[h*size+3, j*size+4]
        assert not target[h*size+2, row[0]*size+3]
        assert target[h*size+2, row[2]*size+3]
    h, i, j, k = {20: (6, 1, 0, 2), 80: (1, 3, 0, 8)}[n]
    assert i in chart[h] and j == chart[i][2] and k == chart[j][2]
    assert not target[h*size+2, k*size+5]
    assert target[h*size+2, k*size+6]
    # Each first reply misses the peer's third reply, but a seal can
    # always reach the next collection in both directions. These are
    # the premises for the independent-clock speed bound.
    for speed in (F(1, 3), F(499, 1000)):
        cut = switch.even(chart, size-4, speed)
        cone = (cut[:, :, :, None] <= np.arange(size)).reshape(target.shape)
        assert np.array_equal(target, cone)
        for slot in (1, 2, 3):
            for reply in (1, 2, 3):
                arrival = switch.even_cross(reply-4, slot, speed)
                assert -1 < arrival < 1 and (arrival <= 0) == (reply <= slot)
    # Equality at ratio two puts the earliest answer at the peer's final reply.
    assert switch.even_cross(-3, 1, F(1, 2)) == -1


def test_in_flight():
    for base in (6, 600):
        for slot in (1, 2, 3):
            cost = base+2*(3-slot)
            assert switch.cross(-cost, slot, base) == 0
            assert switch.cross(-cost+1, slot, base) == F(base, cost)
            assert switch.cross(-cost-1, slot, base) == -1
            assert switch.cross(0, slot, base) == base
    with pytest.raises(ValueError):
        switch.marks(5, 5)


def test_tied_tags():
    with pytest.raises(ValueError, match="Tied"):
        prefix.delivered(np.ones((2, 6, 3)), [[], []], [[], []])


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_prefix_replay(panel):
    chart, result = panel
    assert prefix.replay(Path(os.environ["OPH_REPLAY_KERNEL"]), chart) == result
