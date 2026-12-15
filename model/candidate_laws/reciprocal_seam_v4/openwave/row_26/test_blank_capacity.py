"""The four parity branches on the blank, independently of any geometric dictionary."""

from fractions import Fraction
from math import log

import numpy as np

from . import flag_history as h


def test_local_survey_from_two_parity_answers():
    i, x, y = h.EYE, h.X, h.Y
    sym6 = i + x + y + x @ y + y @ x + x @ y @ x
    alt6 = i - x - y + x @ y + y @ x - x @ y @ x
    mix6 = 6 * i - sym6 - alt6
    assert [p.trace() // 6 for p in [sym6, mix6, alt6]] == [10, 16, 1]
    # Each branch's unnormalized output on I/27, times 16*27.
    # At an eigenvalue of the current swap the native visit contributes
    # only a phase. The second projector is on the outside.
    arms = np.array(
        [
            [(i + b * y) @ (i + a * x) @ (i + a * x) @ (i + b * y) for b in (1, -1)]
            for a in (1, -1)
        ]
    )
    np.testing.assert_array_equal(arms.sum((0, 1)), 16 * i)
    np.testing.assert_array_equal(
        arms.trace(axis1=2, axis2=3), 16 * np.array([[12, 6], [6, 3]])
    )
    (ee, eo), (oe, oo) = arms
    np.testing.assert_array_equal(3 * ee - oe, 8 * sym6)
    np.testing.assert_array_equal(3 * oo - eo, 8 * alt6)
    np.testing.assert_array_equal(eo + oe, 2 * mix6)
    kept = 3 * ee + 5 * eo + 4 * oe
    assert Fraction(int(kept.trace()), 5 * 16 * 27) == Fraction(2, 3)
    np.testing.assert_array_equal(kept, 8 * sym6 + 10 * mix6)
    # Verify the full linear functional, including all off-diagonal entries.
    np.testing.assert_array_equal(3 * kept - 160 * i, 4 * h.D60)
    for p, value in [(sym6, -4), (mix6, 5), (alt6, -40)]:
        np.testing.assert_array_equal(h.D60 @ p, value * p)
    # A detector operating only on one or two sites must give zero slope.
    for k in range(3):
        assert not np.any(np.trace(h.D60.reshape((3,) * 6), axis1=k, axis2=k + 3))


def test_sharp_diagonal_failure_and_threshold():
    x, y, i = h.X, h.Y, h.EYE
    alt6 = i - x - y + x @ y + y @ x - x @ y @ x
    distinct = np.diag([int(len(set(word)) == 3) for word in h.WORDS.T])
    # Units ln(3)/12. All 27 word tests see zero. The signed slope is -k.
    invisible = alt6 - distinct
    assert not np.any(invisible.diagonal())
    assert Fraction(int(np.trace(h.D60 @ invisible)), 60 * 12) == Fraction(-3, 10)
    assert np.trace((6 * i - alt6) @ invisible) < 0
    # Put all of the permitted margin on the alternating sector.
    assert Fraction(int((h.D60 @ alt6).trace()) * 27, int(alt6.trace()) * 60) == -18
    assert 0.0183102 < log(3) / 60 < 0.0183103
