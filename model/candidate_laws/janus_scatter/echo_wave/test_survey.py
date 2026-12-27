"""Cross the blind detector with direct local readings and deliberately corrupted charts."""
from itertools import product

import numpy as np
import pytest

from ...janus.fields.transit.erasure import contacts
from .blind import correlate, crossing, infer
from .detector import opposite
from .law import SURVEY, settle
from .panel import received
from .survey_sensor import matched


def test_chart_needs_a_unique_partner():
    # Four authors, synthetic independent input columns, two launch choices.
    edge = opposite([[j for j in range(4) if j != i] for i in range(4)])
    x = np.array(list(product((-1, 1), repeat=12)))
    when = np.broadcast_to(np.array([2, 3, 3, 2]), (len(x), 4))
    answers = np.zeros((len(x), 12, 2), dtype=int)
    for i, j in enumerate(edge):
        r = when[0, i//3]-2
        answers[:, j, r] = x[:, i]
        answers[:, j, 1-r] = 1
    assert np.array_equal(infer(when, x, answers)[0], edge)
    # A reader comparing all slots on entry 3 alone misses the late group.
    wrong = np.full_like(when, 2)
    with pytest.raises(ValueError, match="Unresolved"):
        infer(wrong, x, answers)
    answers[:, 0] = answers[:, 1]
    with pytest.raises(ValueError):
        infer(when, x, answers)
    with pytest.raises(ValueError, match="signs"):
        correlate(when, x, answers*2)


@pytest.mark.parametrize("level", [0, 1])
def test_local_log(level):
    seed = 54090000+level
    n = 20*4**level
    near = contacts(n)
    edge = opposite(near)
    data = []
    for arm in SURVEY:
        books = settle(level, seed, arm=arm)
        assert books == settle(level, seed, arm=arm, order=1)
        assert books == settle(level, seed, arm=arm, order=2)
        if arm == "sham":
            assert books == settle(level, seed)
        data.append(np.frombuffer(received(books, near), dtype="u1"))
    raw = np.stack(data).reshape(1, 3, 3*n, -1)
    live, fixed, _ = matched(raw, edge)
    np.testing.assert_array_equal(live.x, fixed.x)
    books = settle(level, seed, arm="live")
    assert set(live.when[0]) == {2, 3}
    for h, history in enumerate(books):
        peer, ack = history[2].received[0]
        r = 2 if ack[1+near[peer].index(h)].y == 1 else 3
        assert r == live.when[0, h]
        for i in range(3):
            assert live.x[0, 3*h+i] == history[r].reply[i-3].w
            j, word = history[r+2].received[i]
            assert word[1+near[j].index(h)].w == live.fresh[0, edge[3*h+i], r+1]
    rows = crossing(edge, live.when, live.x, live.fresh[:, :, 3:5])
    assert sum(row["slots"] for row in rows) == 3*n
    assert sum(row["count"] for row in rows) == 1
    with pytest.raises(ValueError, match="Departure"):
        matched(raw[:, [1, 0, 2]], edge)
