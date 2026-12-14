from itertools import permutations
import json
import math

import numpy as np
import pytest

from . import overlap as o


def test_positive_control():
    panel = json.loads(o.ex.archive.PANEL.read_bytes())
    w = json.loads(o.OUT.read_bytes())
    assert w == json.loads(json.dumps(o.read()))
    d = w["origin_hops"]
    assert sum(n + 1 for n in panel["productive_ticks"]) == 86526
    for i, j in permutations(range(7), 2):
        # With the trial clocks every start has the same integer delay.
        delay = math.ceil(math.dist(o.POINTS[i], o.POINTS[j]) / o.UNIT)
        assert delay == d[i][j]
    d[1][2] = d[2][1] = 1
    with pytest.raises(AssertionError):
        o.reduction(d)
    with pytest.raises(AssertionError):
        o.flat(d)


def test_threshold_geometry():
    # Directly maximize the two supplier inequalities on a grid as a cross-check.
    v = 1 - math.sqrt(3) / 2
    for y in np.arange(0, 1001) / 1000:
        x = np.arange(0 if y <= 0.5 else 500, int(1000 * y) + 1) / 1000
        t = y / 2 if y <= 0.5 else (x + y) / 2 - v
        assert np.min(t) >= 0
        paths = np.sqrt((x - t) ** 2 + 2 * t * v) + np.sqrt((y - t) ** 2 + 2 * t * v)
        assert paths.max() <= (1 + y) / 2 + 1e-13
