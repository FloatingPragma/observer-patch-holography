"""The input is a frozen simulated count record, independent of a radial model."""

import json
from fractions import Fraction as F
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.cap.check import (
    analyse,
    predict,
)


def test_counts_and_cap_interval():
    receipt = analyse()
    assert receipt == json.loads(Path(__file__).with_name("record.json").read_text())
    lo, hi = map(F, receipt["B_over_A_outer_interval"])
    assert F("0.99921") < lo < 1 < hi < F("1.00097")
    bound = F(receipt["max_cap_fraction_if_A_is_pole"])
    assert predict(0, bound) == lo
    assert predict(0, bound + F(1, 10**9)) < lo
    assert predict(0, bound - F(1, 10**9)) > lo


def test_two_arbitrary_latitudes():
    # Four toy cap areas 3, 4, 5, 6 on a sphere of area 16.
    assert predict(F(3, 16), F(5, 16)) == F(3, 5)
    assert predict(F(4, 16), F(6, 16)) == F(1, 2)
