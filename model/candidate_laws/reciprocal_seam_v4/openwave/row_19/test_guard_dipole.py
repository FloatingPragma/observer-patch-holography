"""Full edge containment, blind source recovery and calibration controls."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import guard_dipole as a


def test_entire_bins_and_uniform_bound():
    bins = [F(1, 8) + F(i, 960) for i in range(347, 380)]
    for m in [F(1, 2), F(53, 100)]:
        reach = max(
            abs((s + offset) / m - 1)
            for s in bins
            for offset in (-F(1, 1920), F(1, 1920))
        )
        if m == F(1, 2):
            assert reach == F(13, 320) < F(2, 3) * F(1, 16)
            assert F(1, 16) + reach < F(85, 100) * F(1, 8)
            assert reach < F(1, 4) - F(3, 16)
        else:
            assert reach + F(1, 32) < F(1, 8)
            assert max(abs(s / (m - s)) for s in bins) < 52


def test_binwise_for_asymmetric_arbitrary_pulses():
    for w in a.d.RADII:
        for r in (0, 0.25, 0.5):
            weights, gain = a.survey((r,), w, 0.5, 2 / 3)
            target = 2 * a.d.N if r == 0 else 0
            np.testing.assert_allclose(
                weights[a.BINS] * gain, target, rtol=0, atol=1e-8
            )
    for r in (0, 1 / 32, 0.25, 0.5):
        weights, gain = a.survey((r,), a.W, 0.53, None)
        target = 2 * a.d.N if r < a.W else 0
        np.testing.assert_allclose(weights[a.BINS] * gain, target, rtol=0, atol=1e-8)


def test_replay_and_control():
    receipt = json.loads(a.OUT.read_text())
    for data in (receipt, a.report()):
        for trial in data["trials"]:
            ref = np.array(trial["one_copy"])
            for row in trial["core"] + trial["guard"] + [trial["inner"]]:
                inside = sum(r < row["w"] for r in row["profile"])
                want = inside * ref[-len(row["rates"]) :]
                np.testing.assert_allclose(row["inferred"], want, atol=1e-8, rtol=0)
            assert trial["clipped"]["inferred"][1] < ref[1] - 2
            first, second = [trial["core"][i]["rates"][1] for i in (1, 4)]
            assert first - second > 2.8e-6
        early, late, _ = data["trials"]
        assert late["one_copy"][1] / early["one_copy"][1] == pytest.approx(81 / 80)
        assert early["one_copy"][0] == pytest.approx(late["one_copy"][0])
