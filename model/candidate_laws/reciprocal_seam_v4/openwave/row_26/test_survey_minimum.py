"""Short exact checks. Run survey_minimum as a module for the full enumeration."""

from collections import Counter
import json

import numpy as np

from . import survey_minimum as sm


def test_sixteen_chords():
    edges = "12 13 15 16 1Y 23 26 2X 2Y 35 36 3X 3Y 5Y 6Y XY".split()
    diagonal = [2, 0, 2, -2, 0, -4, 1, 3, 2, -2, 1, 3, 4, -2, 1, -3]
    off = [-2, 2, -4, 2, 2, 4, -1, -3, -2, 4, -1, -3, -6, 4, -1, 3]
    matrix = np.array([sm.columns()[e] for e in edges])
    assert np.array_equal(diagonal @ matrix, [0] * 30 + [2, 0, 0, 2, 0, 2])
    assert np.array_equal(off @ matrix, [0] * 30 + [0, 2, 2, 0, 2, 0])
    assert sm.minimum(edges) == 16
    for e in edges:
        assert sm.minimum([k for k in edges if k != e]) == 0


def test_short_replay():
    data = json.loads(sm.OUT.read_text())
    assert data["convention"] == "shared slot"
    assert data["markers"] == sm.NAMES == "123456XYWZ"
    assert (
        data["manifest"] == json.loads(sm.sr.pv.guide.guide.OUT.read_text())["manifest"]
    )
    for n in (6, 7, 10):
        assert sm.census(n) == data["panels"][str(n)]
    assert data["panels"]["7"]["16"] == 2
    assert data["panels"]["6"] == {"infeasible": 210}
    assert data["panels"]["10"] == {"infeasible": 3}
    assert Counter(map(sm.minimum, sm.graphs("123456XY"))) == {
        0: 542,
        16: 8,
        20: 5,
        19: 2,
    }
    assert Counter(map(sm.minimum, sm.graphs("12356XYWZ"))) == {0: 1109}
