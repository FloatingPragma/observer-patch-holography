import json
from fractions import Fraction

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.quantum_transfer import native


def test_three_exclusive_seams_recover_the_thirteen_wait_retarded_witness():
    receipt = json.loads((native.HERE / "native.json").read_bytes())
    _, wiring = native.protocol()
    _, _, _, _, boundary = native.geometry(wiring)
    witness = receipt["thirteen_wait_witness_electric_and_field_step_change"]
    # Each selected seam belongs to just one face. Its reading directly gives
    # signed a, its signed field change gives h B. No least-squares or eigenbasis.
    area = 0
    for face in range(boundary.cols):
        i = next(i for i in range(boundary.rows) if boundary[i, face]
                 and sum(abs(v) for v in boundary[i, :]) == 1)
        a, dh = map(Fraction, witness["forward"][i])
        a_read, dh_read = map(Fraction, witness["probe"][i])
        area += a * dh_read - dh * a_read
    phase = area * 3 / 18
    assert 0.1125 < phase < 0.1127
    assert round(phase * 10**12) == receipt["retarded_phase_trillionths"]["h1_3"]["forward"]["13"]


def test_arrival_gain_uses_two_named_taps_and_the_observed_gate_orientation():
    receipt = json.loads((native.HERE / "native.json").read_bytes())
    req, wiring = native.protocol()
    edges, _, _, _, boundary = native.geometry(wiring)
    move = receipt["stock_gate_records"]["forward"][0]
    taps = receipt["arrival_taps"]
    first = min(req["bookings"]["forward"])
    for denom in (3, 4):
        key = f"h1_{denom}"
        readings = receipt["marked_minus_blank_early_electric_thirds"][key]
        assert native.gain_from_arrivals(readings, edges, boundary, taps, move, first) == Fraction(1, denom**2)
        with pytest.raises(AssertionError):
            native.gain_from_arrivals(readings, edges, boundary, [taps[1], taps[0], taps[2]], move, first)
        with pytest.raises(AssertionError):
            native.gain_from_arrivals(readings, edges, boundary, taps, move, first + 1)
        with pytest.raises(AssertionError):
            native.gain_from_arrivals(readings, edges, boundary, taps, [*move[:-1], -move[-1]], first)
