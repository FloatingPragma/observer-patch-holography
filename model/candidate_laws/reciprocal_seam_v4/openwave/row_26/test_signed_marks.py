"""Equal-charge launches, calibration errors and independent clock settings."""

from hashlib import sha256
import json
from math import pi

import numpy as np
import pytest

from . import signed_marks as s


def test_phase_and_exchange_controls():
    one, off, rotated, stopped = s.single()
    assert one["empty"] == pytest.approx(0.5)
    assert one["agree"] == [33 / 64 if k in (7, 9) else 0.5 for k in range(17)]
    assert off["agree"] == [0.5] * 17
    assert rotated["agree"][8] == 9 / 16
    assert min(rotated["agree"]) > 0.5
    assert stopped["agree"] == [9 / 16] * 17
    assert all(
        np.allclose(a["agree"], b["agree"], atol=1e-13, rtol=0)
        for a, b in zip(
            s.single(), json.loads(s.OUT.read_bytes())["single"], strict=True
        )
    )


def test_all_settings_from_closed_return():
    raw = json.loads(s.OUT.read_bytes())
    assert raw["guide_sha256"] == sha256(s.guide.OUT.read_bytes()).hexdigest()
    closed = s.guide.theory(s.guide.HORIZON)
    np.testing.assert_allclose(s.blank(), closed, atol=2e-14, rtol=0)
    assert raw["single_holders"] == 3088 and raw["single_tap_origin"] == 1542
    assert raw["local_writes_per_sweep"] == 2
    assert len(raw["pulses"]) == 10
    for row in raw["pulses"]:
        n, w = row["sweeps_per_unit"], row["width"]
        t, d = s.trials(w, n, ordered=closed)
        assert [t[0], t[-1]] == [row["first_stop"], row["last_stop"]]
        assert row["holders_per_path"] == 4 * max(s.guide.HORIZON, 3 * n // 4) + 8
        assert row["first_tap"] == row["holders_per_path"] // 2 - 2
        assert row["empty"] == pytest.approx(d["blank_chance"], abs=2e-12)
        np.testing.assert_allclose(row["agreement"], d["agree"], rtol=0, atol=2e-14)
        assert row["peak_contrast"] == pytest.approx(max(d["agree"]) - 0.5, abs=2e-14)
        # Direct difference of the supplied primitive, including both boundaries.
        _, g = s.shape(w, n)
        step = np.pad(g, 2)
        signal = n * (step[2:] - step[:-2]) / 2
        assert row["flat_cost"] == pytest.approx(pi * signal @ signal / n, rel=2e-10)
        signs = s.read(n, row["empty"], np.array(row["agreement"]))
        np.testing.assert_allclose(signs, signal**2, rtol=0, atol=2e-7)


@pytest.mark.parametrize("width", s.p.WIDTHS)
def test_independent_signs_remove_response(width):
    n = s.BASE
    k, g = s.shape(width, n)
    stops = np.arange(0, 3 * n // 4 + 1)
    e, r = s.launch(k, g, stops, s.blank())
    assert np.max(abs(r[abs(stops - 3 * n // 8) > width * n + 1])) < 1e-12
    assert max(s.probabilities(e, r)["agree"]) > 0.5005
    a, b = (1 + r) / 2, (1 - r) / 2
    np.testing.assert_allclose((a * a + b * b + 2 * a * b) / 2, 0.5, rtol=0, atol=1e-14)
    _, cold = s.launch(k, g, stops, s.blank(0))
    assert np.max(abs(cold)) == 0
