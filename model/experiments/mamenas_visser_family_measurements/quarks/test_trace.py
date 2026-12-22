import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    AXES,
)

from .__main__ import EDGE, SHIFT, TEMPLATES, pulse, reached_turns, read_fidelity

ROOT = Path(__file__).resolve().parent


def test_sum_of_all_four_equal_effects_and_unique_invariant():
    ket = TEMPLATES[0].ravel()
    aggregate = np.zeros((9, 9), dtype=complex)
    for basis in AXES:
        for v in basis.T:
            joint = np.kron(v, v.conj())
            aggregate += np.outer(joint, joint.conj())
    np.testing.assert_allclose(
        aggregate, np.eye(9) + 3 * np.outer(ket, ket), atol=1e-13
    )
    phase = np.diag(np.exp(2j * np.pi * np.arange(3) / 3))
    commutants = np.concatenate(
        [np.kron(v, v.conj()) - np.eye(9) for v in (SHIFT, phase)], axis=0
    )
    assert np.linalg.matrix_rank(commutants, tol=1e-10) == 8
    np.testing.assert_allclose(commutants @ ket, 0, atol=1e-13)


def test_addressed_pair_propagation_matches_full_registered_36_level_instrument():
    bank = {"phi_estimate": 0.67}
    for sector in (0, 1):
        active, spectator = reached_turns(bank, sector, "native", 1, 1)
        np.testing.assert_allclose(active, pulse(bank, sector, "native", 1))
        _, far = reached_turns(bank, sector, "native", 1, 3)
        np.testing.assert_allclose(far, np.eye(3))
        assert np.linalg.norm(spectator - far) > 0.1
        indices = [
            6 * (3 * sector + i) + 3 * (1 - sector) + j
            for i in range(3)
            for j in range(3)
        ]
        source = np.zeros((36, 36), complex)
        vector = TEMPLATES[0].ravel()
        source[np.ix_(indices, indices)] = np.outer(vector, vector)
        out = law.channel(law.pair_kraus(law.seam_kraus(EDGE, np.sqrt(0.67))), source)
        ref = (active @ TEMPLATES[0] @ spectator.T).ravel()
        np.testing.assert_allclose(
            out[np.ix_(indices, indices)], np.outer(ref, ref.conj()), atol=1e-12
        )
        assert np.trace(out).real == pytest.approx(1)


def test_held_readings_and_blind_controls():
    data = json.loads((ROOT / "results.json").read_bytes())
    for lab in data["labs"]:
        for key, lot in lab["blind_colour_lots"].items():
            assert lot["measured_twist"] == lab["blind_key"][key]
            lo, hi = read_fidelity(lot["tag_banks"])["interval"]
            assert (lo > 0.99) if lot["measured_twist"] == 0 else (hi < 0.01)
        readings = lab["sector_spectroscopy"]
        assert (
            readings["0"]["rate_interval_rad_per_accepted_tick"][0]
            > readings["1"]["rate_interval_rad_per_accepted_tick"][1]
        )
        for group in readings.values():
            lo, hi = group["three_tick_forecast_from_two"]
            cold = group["trials"]["native/neighbour/3"]["trace_readout"]["fidelity"]
            assert lo < cold < hi
            lo, hi = group["independent_colour_control"]["trace_readout"]["interval"]
            assert lo < 1 / 9 < hi
            near = group["trials"]["native/neighbour/2"]["trace_readout"]["interval"]
            far = group["trials"]["native/antipode/2"]["trace_readout"]["interval"]
            assert max(near[0], far[0]) <= min(near[1], far[1])
        first, second = (
            r["trials"]["common frame/neighbour/2"]["trace_readout"]["interval"]
            for r in readings.values()
        )
        assert max(first[0], second[0]) < min(first[1], second[1])
