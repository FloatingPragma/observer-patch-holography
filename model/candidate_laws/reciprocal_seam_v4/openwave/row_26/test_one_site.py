"""The geometric information survives replacing every sign by a constant."""

from fractions import Fraction
import json

import numpy as np
import pytest

from . import one_site as a


def test_exact_guard_and_conditional_means():
    m = Fraction(17, 32)
    for j in range(347, 380):
        s = Fraction(1, 8) + Fraction(j, 960)
        lo, hi = (s - m - Fraction(1, 1920), s - m + Fraction(1, 1920))
        assert -Fraction(1, 16) < lo < hi < 0
        for d in (Fraction(1, 16), Fraction(1, 8)):
            assert ((hi / d) ** 2 - (lo / d) ** 2) / 4 == -(m - s) / d * (hi - lo) / (
                2 * d
            )


def test_single_appointment():
    saved = json.loads(a.OUT.read_text())
    for data, old in zip(a.report()["trials"], saved["trials"], strict=True):
        for item in [data, old]:
            d, mode = item["distance"], item["mode"]
            k = a.read(item["records"])
            if mode == "unpaired":
                assert k is None and item["pair_vector"] is None
                continue
            np.testing.assert_allclose(k, item["inverse_vector"], atol=1e-12)
            assert k @ a.AXIS == pytest.approx(1 / d)
            if mode == "biased":
                assert k @ a.SIDE < -2
                continue
            np.testing.assert_allclose(k, a.AXIS / d, rtol=1e-12)
            if mode == "pulse":
                assert item["records"]["delay"] > 5.7e-7
                ref = a.pair.rim(d, a.pair.R, item["shift"])["scores"]["dipole"]
                np.testing.assert_allclose(
                    item["pair_vector"], ref * a.AXIS, rtol=1e-10
                )
            else:
                assert item["pair_vector"] is None


def test_withheld_stop_labels():
    saved = json.loads(a.OUT.read_text())
    for (d, shift), old in zip(
        [(1 / 16, 0), (1 / 8, 0), (1 / 8, 6)], saved["blind"], strict=True
    ):
        for pair in [old, a.hidden(d, shift, gains=(0.2, 0.7))]:
            np.testing.assert_allclose(a.two_dates(*pair), a.AXIS / d, rtol=1e-10)


def test_clipped_bins_do_not_fix_the_radius():
    data = a.observation(0.03, 0, "labels")
    assert abs(a.read(data) @ a.AXIS - 1 / 0.03) > 0.001
