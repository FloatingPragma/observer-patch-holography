"""Independent checks of the physical-port clock, held modes and packet acquisition."""

import json
from math import pi

import numpy as np
from scipy.linalg import eigvalsh

from model.candidate_laws.reciprocal_seam.openwave.row_30 import cell_readings as cells


def test_complete_cell_acquisition_and_clock_alias_control():
    record = cells.result()
    assert cells.matches(cells.OUT, record)
    assert record["confidence_marginals"] == 267 <= cells.MAX_BANKS
    counts = dict(record["reference_dimer"]["calibration_ticks_and_right_clicks"])
    assert abs(counts[.5]/cells.SHOTS-.5) < cells.RADIUS
    assert counts[1] == counts[3] == cells.SHOTS
    assert record["same_K_arms_longest_XY_bright"][0] == cells.SHOTS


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
    for row in record["held"]:
        actual = frequency(row["measured_indices"]) - carrier
        for line, observed in zip(actual, row["signed_clock"], strict=True):
            a, b = observed["signed_frequency_nano"]
            assert a <= 1e9*line <= b
            absolute = (a,b) if a > 0 else (-b,-a)
            for name in ("linear_cone_prediction_nano", "mouth_symbol_prediction_nano"):
                low, high = row[name]
                assert max(low, absolute[0]) <= min(high, absolute[1])
        assert actual[0] < 0 < actual[1]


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
