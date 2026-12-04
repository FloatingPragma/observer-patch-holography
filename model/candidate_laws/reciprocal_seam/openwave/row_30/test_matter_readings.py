"""Controls for the spatial route, single-stock temporal reader and held forecasts."""

import json
from math import tau

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_30 import matter_readings as meter
from model.candidate_laws.reciprocal_seam.openwave.row_29.wave_clock import tangent
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches


def test_one_stock_source_restores_every_relay_and_sets_the_two_signed_phase_slopes():
    size = 9
    envelope = meter.source_envelope(size)
    state = meter.prepare(envelope, size, 4, 7)
    a = state[::2].reshape(size, size)
    assert np.count_nonzero(state[1::2]) == 0
    np.testing.assert_allclose(np.abs(a), 1/size, atol=1e-14)
    np.testing.assert_allclose(np.roll(a, -1, axis=0), np.exp(4j*tau/size)*a, atol=1e-12)
    np.testing.assert_allclose(np.roll(a, -1, axis=1), np.exp(7j*tau/size)*a, atol=1e-12)


def test_surveyed_routes_act_in_opposite_directions_on_the_two_sublattices():
    n = 9
    owner, _, _ = tangent(n)
    for route, (dm, dn) in zip(meter.translation_routes(n), ((1, 0), (0, 1)), strict=True):
        np.testing.assert_array_equal(np.sort(route), np.arange(2*n*n))
        for m in range(n):
            for k in range(n):
                assert route[owner(m, k, 0)] == owner(m+dm, k+dn, 0)
                assert route[owner(m, k, 1)] == owner(m-dm, k-dn, 1)


def test_held_forecasts_and_identically_timed_opposite_windings():
    records = json.loads(meter.OUT.read_bytes())
    assert matches(meter.OUT, meter.report())
    held = records["held_records"]
    for row in held:
        prediction = row["lattice_point_forecast_micro"]
        low, high = row["temporal_half_beat_micro"]
        assert low <= prediction <= high
    assert [held[i]["long_wave_forecast_overlaps"] for i in (3, 7, 11)] == [False]*3
    assert held[4]["B_clicks"] == [0, 0]
    assert held[4]["temporal_half_beat_micro"][1] < 1600
    assert held[0]["temporal_half_beat_micro"][0] > 108000
    assert held[8]["temporal_half_beat_micro"][0] > 116000
    original, mirror = held[2], held[-1]
    assert [(a+b) % meter.SIZE for a, b in zip(original["read_winding_indices"],
                                                mirror["read_winding_indices"], strict=True)] == [0, 0]
    assert original["lattice_point_forecast_micro"] == mirror["lattice_point_forecast_micro"]
    assert records["ordinary_quiet_control_B_clicks"] == [0, 0]
    assert all(not meter.winding_indices(row, meter.SIZE)
               for row in records["site_copy_control"]["translation_plus_clicks"])


def test_two_site_reference_changes_sign_only_on_the_selected_axis_and_reversed_route():
    d = json.loads(meter.OUT.read_bytes())
    for arm in d["translation_standards"]:
        for axis, (x, y) in enumerate(arm["translation_plus_clicks"]):
            low, high = meter.probability_interval(x)
            assert low <= .5 <= high
            low, high = meter.probability_interval(y)
            if axis == arm["prepared_axis"]:
                assert (.5 < low) if arm["route_sense"] == 1 else (high < .5)
            else:
                assert low <= .5 <= high


def test_missing_spatial_coherence_and_mismatched_clocks_fail_closed():
    records = json.loads(meter.OUT.read_bytes())
    row = records["held_records"][2]
    clock = records["calibration"]["elapsed_exposures"]
    gain = (.499, .501)
    copy = records["site_copy_control"]
    with pytest.raises(ValueError, match="translation character"):
        meter.forecast(copy["translation_plus_clicks"], gain)
    forecast = meter.forecast(row["translation_plus_clicks"], gain)
    with pytest.raises(ValueError):
        meter.score(forecast, [0, 0], row["alias_check_B_clicks"], clock,
                    records["calibration"]["alias_check_exposure"], 3*gain[1])


def test_point_forecast_in_the_gap_between_aliases_is_rejected():
    d = json.loads(meter.OUT.read_bytes())
    row = d["held_records"][3]
    intervals = row["two_booking_bands_micro"]
    assert len(intervals) == 2 and intervals[0][1] < intervals[1][0]
    assert intervals[1][0] <= row["temporal_half_beat_micro"][0] <= row["lattice_point_forecast_micro"]
    forecast = meter.forecast(row["translation_plus_clicks"], (.499, .501))
    gap = (intervals[0][1] + intervals[1][0])/2e6
    with pytest.raises(ValueError, match="every permitted alias"):
        meter.score((*forecast[:3], gap), row["B_clicks"], row["alias_check_B_clicks"],
                    d["calibration"]["elapsed_exposures"], d["calibration"]["alias_check_exposure"], 1.503)


def test_nonselective_location_copy_gives_the_same_timing_for_the_whole_phase_grid():
    # A complete location copy on release removes off-diagonal terms and leaves
    # every A owner with equal statistical weight. Independently sum the B
    # probability of its uniform Fourier mixture at both calibrated durations.
    records = json.loads(meter.OUT.read_bytes())
    control = records["site_copy_control"]
    outcomes = [*control["B_clicks"], control["alias_check_B_clicks"]]
    times = [*records["calibration"]["elapsed_exposures"], records["calibration"]["alias_check_exposure"]]
    momenta = tau*np.arange(meter.SIZE)/meter.SIZE
    u, v = np.meshgrid(momenta, momenta, indexing="ij")
    omega = np.sqrt(np.maximum(0., 3 + 2*np.cos(u) + 2*np.cos(v) + 2*np.cos(u-v)))/2
    for t, clicks in zip(times, outcomes, strict=True):
        expected = np.mean(np.sin(omega*t)**2)
        lower, upper = meter.probability_interval(clicks)
        assert lower <= expected <= upper
