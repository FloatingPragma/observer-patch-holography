"""Replay the pilot rates and spacetime comparisons including controls."""

import json
import numpy as np

from . import priority_echo as e
from . import relay_slice as s


def test_priority_receipt_and_both_directions():
    old = json.loads(e.OUT.read_text())
    new = e.report()
    assert old["pairs"] == new["pairs"] == 19900
    assert old["worst_calendar_residual"] == new["worst_calendar_residual"] == 0
    assert old["examples"] == new["examples"]
    for a, b in zip(old["trials"], new["trials"], strict=True):
        for x in a, b:
            assert min(x["minimum_reverse"], x["minimum_joint_bound"]) > 0.05459
            assert x["links"] == 199 and x["number"] == 45 * 199
    for r in old, new:
        ctrl = r["idle_control"]
        assert (
            ctrl["home"],
            ctrl["far"],
            ctrl["first_far"],
            ctrl["far_ready"],
            ctrl["home_hit"],
        ) == (2678, 2687, 7, 8, 16)
        np.testing.assert_allclose(
            ctrl["return_rates"], [0.03073674416980818] * 4, atol=1e-14, rtol=0
        )
        assert ctrl["half_corrected"] == [6.5, 6, 5.5, 5]
        f = r["with_departures"]
        assert (
            sum(f["contact_residuals"].values()) == 198
            and "0" not in f["contact_residuals"]
        )
        length = np.diff(f["length_twice"])
        offset = np.diff(f["offset_twice"])
        assert np.min(length) == 2 and np.max(length) == 8
        np.testing.assert_array_equal(
            length - offset, 2 * np.array(f["wait_right"][:-1])
        )
        np.testing.assert_array_equal(
            length + offset, 10 - 2 * np.array(f["wait_right"][1:])
        )
        assert f["unit_span_64"] == 317 / 995 and f["band"] == 88 / 995
        assert min(f["shifts"]) > 3.32e-5
    assert 0.94541**54 < 0.05 and 199 * 0.94541**148 < 0.05


def test_terminal_guarantees_and_control():
    old = json.loads(s.OUT.read_text())
    new = s.report()
    assert old["clock"] == new["clock"]
    assert new["clock"]["split_contacts_by_phase"] == [
        0,
        0,
        59,
        47,
        47,
        0,
        0,
        64,
        56,
        54,
    ]
    for data in old, new:
        a, b, c, d = data["control"]["sums"]
        assert a < 0.968 and d > 1.041
        np.testing.assert_allclose([b, c], 1, atol=1e-13, rtol=0)
    for x, y in zip(new["profiles"], old["profiles"], strict=True):
        for k in ("distribution_change", "shifts"):
            np.testing.assert_allclose(x[k], y[k], rtol=0, atol=1e-13)
        for u in (x, y):
            assert min(u["shifts"][-1], u["uniform_clock"]) > 4.31e-5
            np.testing.assert_allclose(u["shifts"][:2], 0, rtol=0, atol=1e-13)
            assert u["at_41"] > 2e-8
            assert u["band_min"] > 0.00016 and u["minimum_tail"] > -1e-12
            assert u["mean_numerator_floor"] > 0.00869
            assert u["mean_numerator_floor"] / u["full_length_ceiling"] - 1e-6 > 1.64e-5
