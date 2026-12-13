"""Check the three signed contrasts, exact cancellation and both price controls."""

from fractions import Fraction
import json
from math import hypot, pi
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import pair_limit as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_counts_and_cancellation():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    # Columns are line cost, constant excess, mild and strong dressing.
    weights = [Fraction(w, 24) for w in m.WEIGHTS]
    design = [(1, 1, 1, 0), (4, 1, 1, 0), (4, 1, 0, 1)]
    result = np.dot(weights, design)
    assert tuple(result) == (0, 1, Fraction(9, 8), Fraction(-1, 8))
    raw = json.loads(m.SOURCE.read_bytes())
    phases = []
    for j, k in [(1, 1), (4, 1), (4, 0)]:
        banks = raw["observations"][j - 1]["records"][k]["signs"]
        z = complex(*(a - b for a, b, _ in banks))
        phases.append(np.angle(z))
    line = (phases[1] - phases[0]) / 3
    h1 = phases[0] - line
    h0 = phases[-1] - 4 * line
    lo, hi = DATA["observed"]["contrast"]
    assert abs((lo + hi) / 2 - (9 * h1 - h0) / 8) < 1e-14
    assert -2.627e-6 < lo < 0 < hi < 2.44e-6
    assert DATA["observed"]["extra_pair_upper"] == hi
    with pytest.raises(ValueError):
        m.infer([banks, banks])
    with pytest.raises(ValueError, match="Incomplete"):
        banks[0][-1] -= 1
        m.infer([banks] * 3)


def test_signed_extra_shift_and_invisible_common_price():
    g = pi / 4
    mild, strong = [2 * (hypot(g, x / 216) - g) for x in (3, 9)]
    correction = (9 * mild - strong) / 8
    assert 0 < correction < 2e-7
    minus, base, plus = DATA["controls"]
    assert minus["extra_pair_upper"] < DATA["observed"]["contrast"][0]
    assert plus["contrast"][0] > DATA["observed"]["extra_pair_upper"]
    assert base["contrast"][0] < 0 < base["extra_pair_upper"]
    _, links = m.pair.wiring()
    for control in (minus, base, plus):
        r = control["shift"]
        low, high = control["contrast"]
        assert abs((low + high) / 2 - r - correction) < 1e-12
        assert low < r < high
        for (j, k), (value, _) in zip(m.SETTINGS, control["phases"], strict=True):
            expected = j / 12 + (mild if k else strong) + r
            assert abs(value - expected) < 1e-12
    for j, k in m.SETTINGS:
        path, branches = m.pair.PATHS[j - 1]
        sector = m.pair.book(links, (path, branches), k)
        common = m.pair.simulate(sector, path, k, common=4.75)
        np.testing.assert_allclose(
            common, m.shifted(sector, path, k, 0), atol=1e-14, rtol=0
        )
        # On one end by itself the change can have either sign.
        d = (6 * k - 9) / 216
        assert hypot(g, d) - g + d < 0 < hypot(g, d) - g - d
