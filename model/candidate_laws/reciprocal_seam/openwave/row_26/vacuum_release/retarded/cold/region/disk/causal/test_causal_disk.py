"""An exact front and controls for the two independent ways of comparing the pulse."""

import json
from math import sqrt
import numpy as np
from scipy.special import ndtr

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal import (
    pulse as c,
)


def test_native_first_arrival_and_empty_annulus():
    assert c.integer() == dict(
        swaps=38, work="1/18", first_rim_flux="1/14348907", first_age=8
    )
    # Advance the electric seams directly on the three directed bonds.
    shifts = ((1, 0), (0, 1), (-1, 1))
    sides = 48
    q = np.zeros((sides, sides))
    q[0, 0] = 1

    def edges(g):
        return np.array([g - np.roll(g, d, axis=(0, 1)) for d in shifts])

    E = edges(q)
    B = q * 0
    for n in range(1, 9):
        B -= (
            sum(
                e - np.roll(e, (-i, -j), axis=(0, 1))
                for e, (i, j) in zip(E, shifts, strict=True)
            )
            / 3
        )
        E += edges(B) / 3
        if n < 8:
            assert B[8, 0] == 0
        if n <= 6:
            assert not E[:, 8, 0].any()
    np.testing.assert_allclose(B[8, 0], 1 / (3 * 9**7), rtol=1e-13, atol=0)


def test_stored_two_disk_readings():
    prior = json.loads((c.HERE.parent / "readings.json").read_text())
    record = json.loads((c.HERE / "readings.json").read_text())
    for chart in record["charts"]:
        a, b = chart["radii"]
        np.testing.assert_allclose(2 * np.pi * np.square([a, b]) / sqrt(3), [241, 931])
        for row in chart["records"]:
            if row["age"] < 2:
                for r, label in zip(c.CUTS, ["inner", "outer"], strict=True):
                    settings = prior[str(chart["period"])]["data"][str(r)]["readings"]
                    key = "slope" if row["age"] == 0 else "later"
                    ref = (
                        settings["tight"][key] / 18
                        if row["profile"] == "one"
                        else settings["disk/5/4"][key]
                    )
                    np.testing.assert_allclose(row[label], ref, rtol=2e-12)
            assert (
                row["outer"]
                > row["inner"]
                > row["full_gaussian"]
                >= 4 * row["work"] / sqrt(3)
            )
            assert row["sign_information"] >= row["sign_lower"] > 0
            assert abs(row["time_mismatch"]) < 0.006
            assert row["minimum_residual"] > 3.8


def test_finite_probability_without_identifying_the_arm():
    sample = json.loads((c.HERE / "readings.json").read_text())["charts"][-1]["records"]
    for row in sample:
        hit = ndtr(row["signal"] / sqrt(row["variance"]))
        channel = np.array([[0.5, 0.5], [hit, 1 - hit], [1 - hit, hit]])
        # Without the label, threshold the absolute value instead of the sign.
        assert sample[0]["tail_blank"] == row["tail_blank"]
        assert row["tail_occupied"] > row["tail_blank"] + 0.02
        for p in [0.01, 0.5, 1]:
            prior = np.array([1 - p, p / 2, p / 2])
            y = prior @ channel
            gain = np.sum(prior[:, None] * channel * np.log(channel / y))
            np.testing.assert_allclose(gain, p * row["sign_information"], atol=2e-15)
            # A sign already revealed at the receiver carries no further uncertainty.
            for arm in channel:
                assert np.sum(arm * np.log(arm / arm)) == 0
