"""Check the work signs without calibrating an angle or fitting a work value."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from ..row_23 import blind_gap
from . import paired_work as pw


def test_sign_held_rates_and_resolution():
    saved = json.loads(pw.OUT.read_text())
    replay = json.loads(json.dumps(pw.report()))
    for k in ("I", "II"):
        panel = replay["settings"][k]
        baseline = saved["settings"][k]
        assert panel["work"] == ("-1/36" if k == "I" else "1/36")
        assert panel["pulse"] == "1/18"
        records = panel.pop("rates")
        target = baseline.pop("rates")
        for stop, pairs in records.items():
            np.testing.assert_allclose(pairs, target[stop], atol=1e-12, rtol=0)
            for p, odd, p2 in pairs:
                assert p > 0.49 and abs((0.5 - odd) / p) < 0.054
                assert abs(blind_gap.forecast(p, odd) - p2) < 2e-14
        for name in ("material", "ratio"):
            np.testing.assert_allclose(
                panel.pop(name), baseline.pop(name), atol=1e-12, rtol=0
            )
        a, b = pw.estimate(records, 1)
        assert b > 0.0707 and abs(a / b - (-0.5 if k == "I" else 0.5)) < 1e-12
        eps = 0.0001
        error = 4 * eps * 1.054 / (0.49 - eps)
        assert 1.5 * error / (0.0707 - error) < 0.019
        # Losing the sign on both contacts reverses the work conclusion.
        rows = records["return"]
        records["return"] = [[p, 1 - o, p2] for p, o, p2 in rows]
        opposite, _ = pw.estimate(records, 1)
        assert abs(a + opposite) < 2e-14
    assert replay == saved


def test_local_ratios_with_different_display_scales():
    rows = pw.report()["settings"]
    for key, expected in (("I", [1, -2]), ("II", [2, -1])):
        terms = []
        for stop in ("launch", "blank", "return"):
            pair = rows[key]["rates"][stop]
            terms.append(np.array([(0.5 - o) / p for p, o, _ in pair]))
        a, b = terms[0] - terms[2], terms[1] - terms[2]
        assert np.min(b) > 0.03535
        e = 1.054 * 0.0001 / (0.49 - 0.0001)
        weight = sum(1 + abs(r) + abs(r - 1) for r in expected) / 2
        assert weight == 4 and weight * e / (0.03535 - 2 * e) < 0.025
        for gain in (np.ones(2), np.array([1.0, 1.0 / 3])):
            np.testing.assert_allclose(
                (a * gain) / (b * gain), expected, rtol=0, atol=2e-12
            )
        if key == "I":
            assert abs((a @ gain) / (b @ gain) - 0.25) < 1e-12


def test_no_fractional_handoff():
    with pytest.raises(ValueError, match="integer electric"):
        pw.rates((1597177784, 1597177787), (5, 4), F(-53, 162))
