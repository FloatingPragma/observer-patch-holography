import copy
from fractions import Fraction
import json

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.receiver_scale import measure


ADDRESS = np.diag([0., 1.])
SWAP = np.array([[0., 1.], [1., 0.]])


def mean(operator, density):
    value = np.trace(operator @ density)
    assert abs(value.imag) < 1e-12
    return value.real


def kick_response(hamiltonian, density, q):
    velocity = 1j * (hamiltonian @ ADDRESS - ADDRESS @ hamiltonian)
    q_plus = expm(1j * q * ADDRESS)
    q_minus = q_plus.conj().T
    plus = q_plus @ density @ q_minus
    minus = q_minus @ density @ q_plus
    work = mean(hamiltonian, (plus + minus)/2 - density)
    speed = mean(velocity, (plus - minus)/2)
    return work / (1 - np.cos(q)), speed / np.sin(q)


@pytest.mark.parametrize("gain", [0.5, 1., 1.75])
@pytest.mark.parametrize("offset", [0., 11.25])
def test_finite_impulse_identity_from_unitary_ports(gain, offset):
    data = measure.run()
    for arm in data["readings"].values():
        for label, record in arm.items():
            detuning = float(Fraction(record["detuning"]))
            action = np.pi/2 if label == "short_blank" else np.pi
            h = offset * np.eye(2) - gain * SWAP/2 + detuning * ADDRESS
            state = expm(-1j * action * h)[:, 0]
            density = np.outer(state, state.conj())
            transferred = mean(ADDRESS, density)
            for q in (0.27, np.pi/2, 2.4):
                np.testing.assert_allclose(kick_response(h, density, q),
                                           detuning * transferred, atol=1e-12)
            if gain == 1:
                np.testing.assert_allclose(record["calculated_coefficient"],
                                           detuning * transferred, atol=6e-11, rtol=0)
                assert record["transfer_interval"][0] <= transferred <= record["transfer_interval"][1]


def test_which_word_read_destroys_impulse_at_identical_final_occupancy():
    h = -SWAP/2 + ADDRESS/2
    state = expm(-1j * np.pi * h)[:, 0]
    coherent = np.outer(state, state.conj())
    erased = np.diag(np.diag(coherent))
    assert mean(ADDRESS, coherent) == mean(ADDRESS, erased)
    assert kick_response(h, coherent, 1.2)[0] > 0.38
    np.testing.assert_allclose(kick_response(h, erased, 1.2), 0, atol=1e-14)


def test_changed_exchange_and_optical_responses():
    local = measure.receipt(measure.AREA, measure.AREA_SHA)
    remote = measure.receipt(measure.CURRENT, measure.CURRENT_SHA)
    for arm in (row for row in local["records"] if not row["area_gain_control"]):
        # Half the exchange coefficient at both ends, preserving the field,
        # charge words and readout. Evaluate it from the matrix exponential.
        detuning = float(measure.charge_detuning(arm, -1))
        state = expm(-1j * np.pi * (-SWAP/4 + detuning * ADDRESS))[:, 0]
        held = arm["two_remote_forecasts"][0]["stock_outcomes_in_independent_bank"]
        assert abs(state[1])**2 < measure.band(held, local["shots_per_bank"])[0]
    for placement in remote["placements"]:
        with pytest.raises(ValueError, match="silent port"):
            measure.remote_count(placement, "uniform_changed_field", remote["copies_per_bank"])


def test_frozen_counters_and_missed_cut():
    assert json.loads(measure.RESULT.read_text()) == measure.run()
    with np.load(measure.BOOKING, allow_pickle=False) as booking:
        assert int(booking["level"]) == 1
        assert 13 in booking["neighbors"][10]
        assert 10 in booking["neighbors"][13]
        assert tuple(booking["primary_rows"][[10, 11], 0]) == (2, 0)
    area = measure.receipt(measure.AREA, measure.AREA_SHA)
    corrupted = copy.deepcopy(area["records"][0])
    corrupted["incident_counter_totals_blank_faces_reverse_double"][0][0] += 1_500_000
    with pytest.raises(ValueError, match="single admissible count"):
        measure.cut_count(corrupted, 0, area["shots_per_bank"], 1_000_000)
