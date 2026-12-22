"""Independent checks of the cell, relay process, finite implication and atlas ancestry."""

import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_family_measurements.assignments.bosons.__main__ import (
    BASIS, DUAL, EDGES, FILE, FRAME, HERE, LIMIT, MODES, PROCESS_ERR, ROOT,
    SHOTS, colour_cross, incidence,
)


@pytest.fixture(scope="module")
def run():
    return json.loads(FILE.read_text())


def rank_mod_two(rows):
    """A nonzero minor modulo 2 is a nonzero integer minor."""
    words = [sum(1 << j for j, x in enumerate(row) if x % 2) for row in rows]
    pivots = {}
    for x in words:
        while x:
            bit = x.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = x
                break
            x ^= pivots[bit]
    return len(pivots)


def test_exact_enrollment_and_static_ward_identity():
    faces, edges, mapping, d, c = incidence()
    assert {tuple(sorted((mapping[a], mapping[b]))) for a, b in edges} == set(mv.LABELLING)
    assert len(set(faces)) == 20 and all(len(set(f)) == 3 for f in faces)
    assert rank_mod_two(c) == 19 and np.all(c.sum(axis=0) == 0)
    assert rank_mod_two(d) == 11 and np.all(d.sum(axis=1) == 0)
    assert np.all(c @ d == 0) and np.all(d.T @ c.T == 0)
    assert np.any(abs(c) @ d != 0)
    assert np.allclose(np.linalg.eigvalsh(c.T @ c)[11:14], 3 - np.sqrt(5))


def test_held_loops_native_gradients_and_matched_pulse(run):
    assert run["raw_banks"] == 2100 <= LIMIT
    assert len({lab["seed"] for lab in run["readers"]}) == 2
    faces, edges, _, d, c = incidence()
    selected = edges.index((0, 1))
    for reader in run["readers"]:
        assert sum(reader["accepted_history_to_appointment"]) == 1
        cell = reader["cell"]
        assert max(abs(np.array(cell["endpoint_gradient_curl"]))) < cell["joint99_curl_allowance"]
        endpoints = np.array(cell["independent_endpoint_counts"]) / SHOTS
        assert np.allclose(c @ (endpoints[:, 1] - endpoints[:, 0]), cell["endpoint_gradient_curl"])
        for menu, data in cell["link_menus"].items():
            pulse = 0. if menu == "gradient" else .36
            expected = c[:, selected] * pulse
            for row, truth in zip(data["held_face_phase_banks"], expected, strict=True):
                assert row["compatible"] and row["interval"][0] <= truth <= row["interval"][1]
            currents = data["variational_current_from_face_counts"]
            assert np.max(abs(d.T @ currents)) < 1e-12
            low, high = data["source_edge_current_interval"]
            assert low <= 2 * pulse <= high


def test_full_process_tomography_and_fixed_line_bounds(run):
    assert np.allclose(np.einsum("iab,jba->ij", BASIS, BASIS), np.eye(9))
    assert np.allclose(FRAME @ DUAL, np.eye(9)) and np.linalg.matrix_rank(FRAME[:6]) < 9
    for lab in run["readers"]:
        triplet = lab["triplet"]
        s = np.sqrt(triplet["stock"]["frozen_phi"])
        state = [mv.seam_kraus(e, s)[0][:3, :3] for e in EDGES]
        exact = [np.einsum("iab,jba->ij", BASIS[1:], u @ BASIS[1:] @ u.conj().T).real for u in state]
        measured = [(DUAL @ (np.array(b) / SHOTS) @ DUAL.T)[1:, 1:]
                    for b in triplet["menus"]["native"]["bank_counts_by_gate_effect_source"]]
        assert all(np.linalg.norm(a - b, 2) <= PROCESS_ERR for a, b in zip(measured, exact, strict=True))
        for u in state:
            assert np.max(abs(u.imag)) < 1e-14
            assert np.allclose(np.diag(u @ np.eye(3) @ u.conj().T), 1)
        exact_sv = np.linalg.svd(np.vstack([x - np.eye(8) for x in exact]), compute_uv=False)[-1]
        row = triplet["menus"]["native"]["common_fixed_line"]
        assert row["simultaneous_interval"][0] <= exact_sv <= row["simultaneous_interval"][1]
        assert row["min_mean_pure_projector_escape_lower_bound"] > .00593
        ctrl = triplet["menus"]["supplied_doublet_singlet"]
        assert ctrl["common_fixed_line"]["simultaneous_interval"][0] == 0
        assert ctrl["spectator_return"] == [SHOTS, SHOTS]
        for which, u in enumerate(state):
            assert np.allclose(np.sort(np.angle(np.linalg.eigvals(u))),
                               np.array([-1., 0., 1.]) * triplet["single_gate_angles"][which])
        # Regression control. A common invariant spectator is possible when the same rotation is used twice.
        assert np.linalg.svd(np.vstack([exact[0] - np.eye(8)] * 2), compute_uv=False)[-1] < 1e-12


def test_each_colour_direction_and_positive_control(run):
    for lab in run["readers"]:
        menus = lab["triplet"]["menus"]
        assert set(menus["native"]["crossing_by_colour"]) == set(MODES)
        for name in MODES:
            assert menus["native"]["crossing_by_colour"][name]["interval"][1] < .01392
            assert menus["supplied_complex_colour"]["crossing_by_colour"][name]["interval"][0] > .2429
        assert all(abs(x["opposite_subspace_amplitude"]) < 1e-14 for x in colour_cross([np.eye(8)]).values())


def test_atlas_sources():
    atlas = json.loads((HERE / "atlas.json").read_text())
    assert set(atlas) == {"photon", "gluon", "W", "Z", "H"}
    for row in atlas.values():
        assert set(row) == {"observable", "premise", "consequence", "scope", "remaining", "theorems"}
        assert all(isinstance(v, str) and v for k, v in row.items() if k != "theorems")
        assert 1 <= len(row["theorems"]) <= 4
        assert all((ROOT / path).is_file() for path in row["theorems"])


def test_checked_propagating_gap_ancestry(run):
    archive = run["prior_propagating_field_gaps"]
    assert archive["mesh"] == 128 and archive["coverage"] == .99
    assert (ROOT / archive["source"]).is_file()
    for reader in archive["readers"]:
        for name in ["photon+", "photon-", *MODES]:
            data = reader["channels"][name]
            gap = data["routed_held_rest_rad_per_tick"]
            assert gap[0] == gap[1] == 0 and 0 < gap[2] < .000107666
            assert 0 < data["routed_held_rest_Z_scale_GeV"][2] < .02094
            assert data["lifted_held_rest_rad_per_tick"][1] > .16717
