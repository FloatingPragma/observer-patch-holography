"""Independent checks on three calibrated but differently centered screens."""

import pytest
from sympy import Matrix
from sympy import Rational as Q

from . import rail_shared as s
from .rail_motion import read


def test_all_held_and_relative_frame():
    rec = read("rail_shared")
    assert rec == s.make()
    assert rec["held_bearing_and_clock_predictions"] == 54
    m = Matrix(rec["first_transform"]).applyfunc(Q)
    # Independent flat-chart translation and clock-origin change.
    a, b, c = s.control()
    for row in (a[0], a[7], a[11]):
        t, x, y, z, w = m * s.launch(*row)
        source = s.launch(*row)
        e = source[0] + source[4]
        assert t + w == e * Q(5, 4)
        assert (x, y, z) == (source[2], source[3], source[1] - e * Q(3, 10))
    assert s.compare(c[:5], b[:5]) * s.compare(a[:5], c[:5]) == m


def test_clock_error_and_lost_marker():
    a, b, _ = s.control()
    n, lo, hi = b[1]
    b[1] = n, lo, hi * Q(101, 100)
    with pytest.raises(ValueError, match="intervals"):
        s.compare(a[:5], b[:5])
    with pytest.raises(ValueError, match="independent"):
        s.compare([a[0]] * 5, b[:5])
    with pytest.raises(ValueError, match="ordered"):
        s.launch(n, hi, lo)
    with pytest.raises(ValueError, match="outside"):
        s.receive(Matrix([1, 1, 1, 0, 0]))
