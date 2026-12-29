"""Field phases without passing an entry number to the detector."""

import json
from math import log, sqrt
from itertools import product
from . import clocks as c


def test_masks():
    assert not c.kernel(0, 0, 5, 2)
    _, rows = c.reader.forecast(1)
    occupied = set()
    for h in (0, 58):
        assert not c.kernel(1, h, 3, 2)
        left, right = c.detector(h)
        assert (len(left), len(right)) == (10, 20)
        assert set(left) <= set(right) and occupied.isdisjoint(right)
        occupied.update(right)
        for group in (left, right):
            trajectory = []
            for row in rows:
                mask = 0
                for i in group:
                    mask ^= row[i]
                trajectory.append(mask)
            assert trajectory[2] == 0 and trajectory[5:] == trajectory[:-5]
    assert len(occupied) == 40


def test_identification():
    short = {}
    for a, b in product((0, 1), repeat=2):
        word = c.cycle(a, b)
        assert word == word[::-1]
        for j in range(5):
            window = (word * 3)[j : j + 7]
            single = tuple(x for x, _ in window[:4])
            expected = j if a or b else None
            assert (
                c.decode(window[:2]) == c.decode(single, True) == (expected, window[2:])
            )
            for k in (single[:3], window[0]):
                short.setdefault(k, set()).add(expected)
    assert short[(0, 0, 0)] == {None, 1}
    assert short[(0, 0)] == {None, 2}


def test_blinded():
    data = json.loads(c.RECORD.read_text(encoding="utf-8"))
    assert data["count"] == c.COUNT == 128 and data["first"] == c.FIRST == 14388000
    r = sqrt(log(2200) / 256)
    stats = data["stats"]
    assert abs(stats["echo"]["both"] / 128 - 9 / 16) <= r
    assert stats["echo"]["matched"] == stats["echo"]["both"]
    for h in ("0", "58"):
        e = stats["echo"][h]
        assert e["active"] == e["correct"] == e["active_perfect"]
        assert e["forecasts"] == e["single_agrees"] == 128
        assert abs(e["active"] / 128 - 3 / 4) <= r
        for arm, m, p in (("free", 15 / 16, 1 / 1024), ("still", 3 / 4, 0)):
            v = stats[arm][h]
            assert abs(v["active"] / 128 - m) <= r
            assert abs(v["active_perfect"] / 128 - m * p) <= r
        assert stats["still"][h]["active_perfect"] == 0
        assert stats["stagger"][h]["forecasts"] < 128
