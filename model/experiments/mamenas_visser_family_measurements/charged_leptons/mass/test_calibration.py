"""Check the charge calibration directly from the deposited public counts and independent matrix actions."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_family_measurements.charged_leptons.mass.__main__ import (
    CENSUS,
    ME,
    MM,
    MT,
    N,
)

HERE = Path(__file__).resolve().parent
R = json.loads((HERE / "results.json").read_bytes())


@pytest.mark.parametrize("changed", [False, True])
def test_whole_cycle_certificate_encloses_direct_liouville_spectrum(changed):
    # Independent eigenphases of the actual superoperator, including whole-cycle aliasing.
    incidence = json.loads(CENSUS.read_bytes())["incident_seam_indices"]
    gates = [
        mv.seam_kraus(edge, np.sqrt(2), commutator=not changed) for edge in mv.LABELLING
    ]
    bands = []
    for s in range(2):
        sub = slice(s * 3, s * 3 + 3)
        for ids in incidence:
            for mask in range(1, 32):
                rotations = [
                    gates[edge][s][sub, sub]
                    for bit, edge in enumerate(ids)
                    if mask >> bit & 1
                ]
                u = np.eye(3, dtype=complex)
                for turn in rotations:
                    u = turn @ u
                angles = np.abs(np.angle(np.linalg.eigvals(np.kron(u, u.conj()))))
                bands.extend(angles[angles > 1e-8])
    key = "commutator_off" if changed else "registered"
    enclosed = R["outward_all_word_bounds"][key]["whole_cycle_principal"]
    assert min(bands) >= enclosed["positive_rate_lower"]
    assert max(bands) <= enclosed["all_rate_upper"]
    assert max(bands) / min(bands) <= enclosed["span_upper"] < MM / ME
    declared = R["five_appointment_words"][key]["whole_cycle_principal"]
    assert abs(declared["all_line_span"] - max(bands) / min(bands)) < 1e-6
    assert len(np.unique(np.round(bands, 8))) == declared["distinct_lines"]
    assert declared["one_percent_two_ratio_matches"] == 0


def test_calibration_and_frozen_holdout():
    p = R["qutrit_pulse"]
    historical = p["uniform_geometry"]["ideal_at_requested_phase"][
        "electron_anchored_MeV"
    ]
    assert 0.001 < historical[1] - MM < 0.0011
    assert 0.05 < historical[2] - MT < 0.06
    fitted = p["one_muon_ratio_calibration"]["ideal_at_requested_phase"][
        "electron_anchored_MeV"
    ]
    lo, hi = map(float, R["frozen_conditional_Koide_tau"]["tau_enclosure_mev_outward"])
    assert abs(fitted[1] - MM) < 1e-9
    assert lo < fitted[2] < hi
    for level in ("12", "13"):
        source = R["singleton_geometric_read"][level]
        counts = source["singleton_counts_by_port"]
        n = sum(counts)
        a = counts[5]
        b = sum(counts[:2])
        assert np.isclose(
            source["exact_fraction_for_archive_with_replacement"],
            (a * (n - b) + (n - a) * b) / n**2,
        )
        assert (
            source["independent_source_fraction_interval"][0]
            < 2 / 9
            < source["independent_source_fraction_interval"][1]
        )


def test_instrument_time_cost_and_geometry():
    for p in R["qutrit_pulse"].values():
        order = np.argsort(
            (
                np.sqrt(2)
                + 2 * np.cos(p["angle_requested"] + 2 * np.pi * np.arange(3) / 3)
            )
            ** 2
        )
        for lab in p["readers"]:
            counts = np.array(lab["counts"])
            assert counts.sum() == N
            assert np.allclose(
                lab["readout"]["electron_anchored_MeV"],
                ME * counts[order] / counts[order[0]],
            )
            assert lab["verified_shared_two_harmonics"]
            assert all(sum(x["counts"]) == N for x in lab["held_counts"])
            assert (
                lab["frequency_interval"][0]
                <= p["implemented_angle"]
                <= lab["frequency_interval"][1]
            )
            assert (
                max(abs(np.array(lab["same_bookings_dephased_counts"]) / N - 1 / 3))
                < 6e-5
            )
    cost = R["conditional_three_tag_maintenance"]
    for row in cost["rows"]:
        for reader in row["readers"]:
            lo, hi = reader["squared_one_service_change"]["phi_interval"]
            assert lo <= cost["equal_computed_one_service_change"] <= hi
            assert (
                reader["host_mismatch_reduction_interval"][0]
                < 0
                < reader["host_mismatch_reduction_interval"][1]
            )
    g = R["proper_rotations_and_face"]
    probabilities = np.array(g["fixed_analyzer_physical_face_turn_probabilities"])
    for counts in g["two_readers_counts_by_launch"]:
        assert np.max(abs(np.array(counts).T / N - probabilities)) < 6e-5
    assert (
        g["proper_rotations"] == 60
        and g["fixed_analyzer_best_permutation_mean"][0] < 0.515
    )
