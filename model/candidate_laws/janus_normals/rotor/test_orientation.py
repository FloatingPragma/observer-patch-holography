from math import isclose

import pytest

from . import measure, orientation


def test_equal_repeat_entropy_and_signed_control():
    with pytest.raises(ValueError):
        orientation.compare(0, 0)
    forward, backward, neutral = orientation.bounds()
    for lo, hi in (forward, backward, neutral):
        assert hi-lo < 1e-13
    assert abs(forward[0]-backward[0]) < 1e-13
    assert isclose(neutral[0]-forward[0], .057842525228764, abs_tol=1e-13)
    observed = set()
    for name, mode, slot, rows in measure.records()[1]["rows"]:
        if name in measure.NAMED and mode == "once" and slot == 1:
            _, d, (_, y, _), _, _ = measure.estimate(mode, slot, rows)
            assert y > d
            observed.add(name)
    assert observed == set(measure.NAMED)
