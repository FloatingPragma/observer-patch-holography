"""Compare the blind local detector to the independently assembled native incidence spectrum."""

from fractions import Fraction as Q
from math import acos

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions.same_flight import line


def test_spectral_intervals_and_independent_native_controls():
    chart, _, _, _, _, _ = line.layout()
    rims = list(chart.faces.values())
    edges = list(chart.edges)
    boundary = np.zeros((len(edges), len(rims)))
    for j, rim in enumerate(rims):
        for u, v in zip(rim, rim[1:]+rim[:1], strict=True):
            boundary[edges.index(tuple(sorted((u, v)))), j] = 1 if u < v else -1
    expected = [acos(1-float(line.STEP)**2*lam/2) for lam in np.linalg.eigvalsh(boundary.T @ boundary)]
    study = line.run()
    assert len(set(T[0] for T in study["clock_station_archive_rows_and_physical_mouths"])) == 3
    for panel in study["directions"].values():
        for station in ("source", "receiver", "receiver_every_other"):
            result = panel[station]
            stride = result["read_every"]
            assert result["held_windows"] > 0
            assert result["held_forecasts"] == len(result["meter_counts"]) - result["fit_readings"]
            assert result["maximum_forecast_half_width_counts"] < line.GRID // 100
            for theta, (lo, hi) in zip(expected, result["phase_nanoradians_per_retained_interval"], strict=True):
                assert lo <= theta*stride*1e9 <= hi
                assert hi-lo < 16_000
    dark = study["central_launch_two_visible_lines"]["phase_nanoradians_per_retained_interval"]
    assert len(dark) == 2
    assert all(lo <= theta*1e9 <= hi for (lo, hi), theta in zip(dark, expected[::2], strict=True))


def test_same_flight_tags_and_quantization_error_at_physical_rims():
    unit = line.packet({1: 1}, 24)
    assert unit["source_write"] == [1]+[0]*23
    assert unit["source_increment"][0] == -2
    assert unit["receiver_increment"][:3] == [0, Q(1, 27), Q(2, 27)]
    held = line.packet({4: 1, 13: -1}, 24)
    for station in ("source", "receiver"):
        signal = unit[station+"_increment"]
        delayed = [((signal[t-4] if t >= 4 else 0) - (signal[t-13] if t >= 13 else 0))
                   for t in range(1, 25)]
        assert held[station+"_increment"] == delayed
        counters = held[station+"_meter"]
        assert all(abs(n-line.GRID*x) <= 2 for n, x in zip(counters, delayed, strict=True))
    shared = line.packet({1: 1}, 4, reverse=True, shared_receiver=True)
    assert shared["receiver_rim"] == [1557806856, 1557806148]
    assert shared["receiver_increment"][0] == Q(-1, 3)


def test_reject_blank_missing_transition_and_held_residual():
    parked = line.packet({}, line.TICKS)
    assert not any(parked["receiver_increment"])
    with pytest.raises(ValueError, match="unobservable"):
        line.spectrum(parked["receiver_meter"], 1)
    two = line._acquire(line.MARKS, line.TICKS, False, central_launch=True)
    with pytest.raises(ValueError, match="resolve this many"):
        line.spectrum(two["receiver_meter"], 1, degree=3)
    corrupted = line.packet(line.MARKS, line.TICKS)["receiver_meter"]
    corrupted[-6] += line.GRID
    with pytest.raises(ValueError, match="reserved temporal reading"):
        line.spectrum(corrupted, 1)


@pytest.mark.parametrize("cadence", [1, 2])
def test_reject_phase_reversal_at_first_held_observation(cadence):
    counts = line.packet(line.MARKS, line.TICKS)["receiver_meter"]
    first_held_tick = 32 + 28*cadence
    broken = [v if t < first_held_tick else -v for t, v in enumerate(counts, 1)]
    with pytest.raises(ValueError, match="reserved temporal reading"):
        line.spectrum(broken, cadence)
