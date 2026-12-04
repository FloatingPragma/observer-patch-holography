"""Check reciprocal off-axis emitter and receiver readings on the dust exterior."""

from fractions import Fraction
from math import cos, sqrt

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_27.source_response import dust_clocks as d


def test_reacquisition_and_held_clock_fraction():
    result = d.run()
    assert matches(d.RECEIPT, result)
    # Archived source counts give ordinary mu=1/12 and held mu=19/132.
    # These rational rate-square predictions use only station radii and clocks.
    for arm, expected in (("blank", 1), ("ordinary", Fraction(141, 142)), ("held", Fraction(1527, 1546))):
        for direction in ("forward", "reverse"):
            rate = sqrt(expected) if direction == "forward" else sqrt(1/expected)
            records = result["readings"][arm]["unequal"][direction]
            lo, hi = records["frequency_ratio_interval"]
            assert lo < rate < hi
            lo, hi = result["readings"][arm]["equal"][direction]["frequency_ratio_interval"]
            assert lo < 1 < hi


def test_both_marks_reach_the_other_flat_beacon():
    for a, b, reverse in ((8., 12., False), (12., 8., True)):
        impact, _ = d.aim(a, b, 0.)
        chord = sqrt(a*a + b*b - 2*a*b*cos(d.ANGLE))
        for momentum, t in ((.7, 3.125), (2., 4.875)):
            arrival, frequency, _ = d.fly(0., a, b, impact, momentum, t, reverse)
            assert abs(arrival - t - chord) < 1e-9
            assert abs(frequency - 1) < 1e-11
