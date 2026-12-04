"""Independent checks of the physical-port clock, held modes and packet acquisition."""

import json
from math import pi

import numpy as np
import pytest
from scipy.linalg import eigvalsh

from model.candidate_laws.reciprocal_seam.openwave.row_30 import cell_readings as cells


def test_complete_cell_acquisition_and_clock_alias_control():
    record = cells.result()
    assert cells.matches(cells.OUT, record)
    assert record["confidence_marginals"] == 270 <= cells.MAX_BANKS
    hand = record["reference_dimer"]
    counts = dict(hand["calibration_ticks_and_right_clicks"])
    assert abs(counts[.5]/cells.SHOTS-.5) < cells.RADIUS
    assert counts[1] == counts[3] == cells.SHOTS
    same_x, same_y = record["same_K_arms_longest_XY_bright"]
    quarter_x, quarter_y = record["quarter_turn_reference_XY_bright"]
    assert same_x == quarter_y == cells.SHOTS
    assert max(abs(clicks/cells.SHOTS-.5) for clicks in (same_y, quarter_x)) <= cells.RADIUS


def test_quarter_tick_separates_the_three_transfer_alias_within_controller_range():
    hand = json.loads(cells.OUT.read_bytes())["reference_dimer"]
    counts = dict(hand["calibration_ticks_and_right_clicks"])
    def compatible(duration, ticks):
        for wait in ticks:
            low, high = cells.binomial_interval(counts[wait])
            if not low <= np.sin(wait*duration/2)**2 <= high:
                return False
        return True

    assert compatible(3*pi, (.5, 1, 3))
    assert compatible(pi, counts) and not compatible(3*pi, counts)
    # All four banks have a 7*pi alias outside the commissioned range.
    assert compatible(7*pi, counts)
    low, high = np.asarray(hand["quarter_clock_exposure_per_tick_nano"])*1e-9
    assert 0 < low < pi < high < 3*pi < hand["controller_max_exposure_per_tick_in_pi"]*pi < 7*pi
    # The deposited interval encloses the confidence limits under the forward law.
    a, b = cells.binomial_interval(counts[.25])
    assert 0 <= a - np.sin(low/8)**2 < 1e-9
    assert 0 <= np.sin(high/8)**2 - b < 1e-9


def test_interior_fourier_columns_predict_every_clock_interval():
    # No phase on any link here. Reconstruct the outgoing native action at an
    # interior cell of a 3x3 open array from plane-wave input on its neighbours.
    board = cells.port_transfer.port_board()
    def owner(m, n, s, p):
        return 24*(3*m+n) + 12*s + p
    edges = []
    for m in range(3):
        for n in range(3):
            for s in (0, 1):
                edges.extend((owner(m,n,s,i), owner(m,n,s,j)) for i,j in board.internal_edges)
            for p, dm, dn in ((0,0,0), (2,-1,0), (8,0,-1)):
                if m+dm >= 0 and n+dn >= 0:
                    edges.append((owner(m,n,0,p), owner(m+dm,n+dn,1,p)))
    h = cells.port_transfer.generator(216, edges)
    middle = slice(owner(1,1,0,0), owner(1,1,1,11)+1)
    def frequency(indices):
        phase = np.fromfunction(lambda m,n: np.exp(2j*pi*((m-1)*indices[0]+(n-1)*indices[1])/cells.N), (3,3))
        beams = np.kron(phase.reshape(-1,1), np.eye(24))
        return eigvalsh((h @ beams)[middle])[:2]
    carrier = frequency(cells.K).mean()
    record = json.loads(cells.OUT.read_bytes())
    short_tick, long_tick = np.asarray(record["reference_dimer"]["quarter_clock_exposure_per_tick_nano"])*1e-9
    for row in record["held"]:
        actual = frequency(row["measured_indices"]) - carrier
        for line, observed in zip(actual, row["signed_clock"], strict=True):
            a, b = observed["signed_frequency_nano"]
            assert a <= 1e9*line <= b
            low, high = observed["measured_clock_signed_frequency_nano"]
            assert low <= a <= b <= high and low*high > 0
            # A larger tick duration moves a signed rate toward zero.
            clocks = (short_tick, long_tick) if b < 0 else (long_tick, short_tick)
            assert 0 <= a*pi/clocks[0] - low < 1 and 0 <= high - b*pi/clocks[1] < 1
            absolute = (a,b) if a > 0 else (-b,-a)
            low, high = row["finite_magnitude_prediction_nano"]
            assert low <= 1e9*abs(line) <= high
            assert max(low, absolute[0]) <= min(high, absolute[1])
            # At these four offsets the leading approximations also agree
            # within the measured uncertainty. Only the finite band is certified.
            for name in ("linear_cone_prediction_nano", "mouth_symbol_prediction_nano"):
                low, high = row[name]
                assert max(low, absolute[0]) <= min(high, absolute[1])
        assert actual[0] < 0 < actual[1]


def test_incompatible_spatial_record_rejects_the_held_clock(monkeypatch):
    board = cells.port_transfer.port_board()
    onsite = cells.bonds(board)
    corner, carrier, plane = cells.at_corner(onsite)
    _, slope = cells.slope_calibration(corner, plane)
    read = cells.translation_readings

    def displaced_reading(key, spinor, indices):
        return read(key, spinor, indices + [12, 0])

    monkeypatch.setattr(cells, "translation_readings", displaced_reading)
    with pytest.raises(ValueError, match="Held clock and spatial forecast disagree"):
        ticks = cells.dimer_hand()["quarter_clock_exposure_per_tick_nano"]
        cells.spectroscopy(board, onsite, corner, carrier, plane, slope, (1, 2), ticks)


def test_packet_mean_and_signed_arrivals_from_full_column_histograms():
    data = json.loads(cells.OUT.read_bytes())
    rows = data["strip_packet"]["terminal"]
    slopes = np.asarray(data["calibrated_cone_slope_nano"])*1e-9
    predicted = slopes*pi*data["strip_packet"]["exposure_in_dimer_ticks"]
    for row, direction in zip(rows, (-1, 1, 0), strict=True):
        counts = np.asarray(row["column_counts_through_last_nonempty"])
        columns = row["first_nonempty_column"]+np.arange(len(counts))
        assert counts.sum() == cells.SHOTS
        mean = columns @ counts/cells.SHOTS
        assert abs(mean-row["observed_mean_column"]) <= 5.1e-6
        assert abs(mean-row["expected_mean_column"]) < (cells.N-1)*cells.RADIUS
        low, high = sorted(direction*predicted)
        assert low - (cells.N-1)*cells.RADIUS <= mean <= high + (cells.N-1)*cells.RADIUS
        bins = [counts[sign].sum() for sign in (columns < -3, abs(columns) <= 3, columns > 3)]
        assert bins == row["left_center_right_counts"]
