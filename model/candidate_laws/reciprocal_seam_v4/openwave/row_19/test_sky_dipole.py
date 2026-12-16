"""Independent angular integral, translation, hidden exterior and failure controls."""

import json

import numpy as np
import pytest
from scipy.integrate import quad

from . import sky_dipole as a

SAVED = json.loads(a.OUT.read_text())


def test_one_direction_bin_by_slice_perpendicular_to_the_survey_axis():
    # Fix y first. This is the opposite integration order to the simulator.
    for w, r, epoch in [
        (1 / 8, 0, a.EPOCHS[0]),
        (1 / 8, 1 / 16, a.EPOCHS[1]),
        (1 / 8, 1 / 4, a.EPOCHS[1]),
        (3 / 16, 1 / 2, a.EPOCHS[0]),
    ]:
        weights = a.weights(w, r, epoch)
        np.testing.assert_allclose(weights.sum(axis=1), [1, 0], atol=1e-14)
        assert np.min(weights[0] - abs(weights[1])) > -2e-14
        for i in [
            355,
            360,
            368,
            round(a.N * (epoch * (1 + w - r) - a.sky.signs.ORIGIN)),
        ]:
            lo, hi = a.EDGES[i : i + 2] / epoch - 1
            breaks = sorted(
                (edge + sign * w) / r
                for edge in [lo, hi]
                for sign in [-1, 1]
                if r and abs(edge + sign * w) < r
            )
            for k in (1, 2):

                def slice_at(y, lo=lo, hi=hi, r=r, w=w, k=k):
                    x0, x1 = np.clip([(r * y - hi) / w, (r * y - lo) / w], -1, 1)
                    return (x1**k - x0**k) / (4 * k)

                direct = quad(slice_at, -1, 1, points=breaks, epsabs=2e-14)[0]
                assert direct == pytest.approx(weights[k - 1, i], abs=2e-14)


def test_unknown_distribution_and_held_pulse_from_actual_signs():
    for new, old in zip(a.report()["trials"], SAVED["trials"], strict=True):
        stamp = a.sky.signs.ORIGIN + a.solo.d.STOPS[0] / a.N
        m, e, p = a.solo.decode(old["one_side"], stamp)
        np.testing.assert_allclose([m, e, p], new["moments"], atol=1e-9)
        for survey, saved in zip(new["surveys"], old["surveys"], strict=True):
            w = survey["w"]
            profile = a.sky.PROFILES[survey["profile"]]
            inside = sum(r < w for r in profile)
            for versions in (saved, survey):
                measured = a.compare(versions["observations"])
                assert measured == pytest.approx(saved["directed"], abs=4e-7)
                assert measured["slope"] * w * w * len(profile) == pytest.approx(
                    inside * e, abs=1e-8
                )
                assert measured["negative_intercept"] * w * w * len(
                    profile
                ) == pytest.approx(inside * p, abs=1e-8)
                unweighted = a.compare(versions["observations"], "no_clock")
                assert unweighted["slope"] * w * w * len(profile) == pytest.approx(
                    inside * m, abs=1e-8
                )
                for row in versions["observations"]:
                    target = e * sum(1 / max(w, r) for r in profile) / len(profile)
                    assert a.read(row, "scalar") / row["epoch"] == pytest.approx(
                        target, abs=3e-9
                    )
        near, middle, _, _, other, _ = new["surveys"]
        for i in (0, 1):
            first, second = [r["observations"][i] for r in (middle, other)]
            assert first["scalar"] == pytest.approx(second["scalar"], abs=1e-14)
            assert abs(first["directed"] - second["directed"]) > 1.7e-7
        assert near["directed"]["slope"] == pytest.approx(
            4 * middle["directed"]["slope"], abs=1e-7
        )


def test_off_centre_interior_and_controls():
    w = 1 / 8

    def trial(r):
        return [a.observation((r,), w, m, 0) for m in a.EPOCHS]

    e = SAVED["trials"][0]["moments"][1]
    assert a.compare(trial(1 / 16))["slope"] == pytest.approx(e / w**2, abs=1e-7)
    assert abs(a.compare(trial(1 / 4))["slope"]) < 1e-7
    # Align the entire exterior on the outward axis. Replacing random y by x
    # reverses the sign of the central response at separation R-w.
    blank, contrast = a.signs(0)
    axial = []
    for m in a.EPOCHS:
        x = np.clip((a.EDGES / m - 1) / (1 / 4 - w), -1, 1)
        weight = np.diff(x * x) / 4
        axial.append(
            dict(epoch=m, blank=blank, directed=(1 + weight @ (a.DATES * contrast)) / 2)
        )
    assert a.compare(axial)["slope"] == pytest.approx(-e / w**2, abs=1e-7)
    # A touching shell has clipped bins. The full-support argument no longer applies.
    assert abs(a.compare(trial(w))["slope"] * w * w - e) > 0.1
    first, second = SAVED["trials"]
    assert second["moments"][1] / first["moments"][1] == pytest.approx(81 / 80)
    assert second["moments"][0] == pytest.approx(first["moments"][0])
