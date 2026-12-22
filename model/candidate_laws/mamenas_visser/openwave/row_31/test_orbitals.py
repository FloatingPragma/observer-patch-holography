import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import cell, federation
from . import experiment as exp


def test_analytic_step_matches_full_sharp_kraus_branch_and_external_formation():
    board = federation(0)
    edges = np.array([*cell().seams, *board.external])
    settings = np.linspace(0, np.sqrt(2), len(edges))
    reduced, _ = exp.rotations(edges, settings)
    generators = law.generators(*law.port_vectors())
    for original, edge, s, R in zip(edges, edges % 12, settings, reduced, strict=True):
        if original[0] // 12 == original[1] // 12:
            full = law.seam_kraus(tuple(edge), s)[0]
        else:
            full = law.kraus(law.seam_unitary(law.seam_terms(*(generators[x] for x in edge)), s))[0]
        np.testing.assert_allclose(full[:3, :3], R, atol=4e-15)
        np.testing.assert_allclose(R.T @ R, np.eye(3), atol=2e-15)


def test_full_twin_material_and_delocalized_calibration_sources():
    tag = exp.local_tag(0, 1)
    tag2 = exp.local_tag(0, 5)
    vacuum = exp.VACUUM
    R = law.seam_kraus((1, 5), .53)[0][:3, :3]
    np.testing.assert_allclose(np.kron(R, R) @ vacuum.ravel(), vacuum.ravel(), atol=1e-15)
    np.testing.assert_allclose(np.kron(R, R) @ tag.ravel(), (R @ tag @ R.T).ravel(), atol=1e-15)
    np.testing.assert_allclose(np.trace(tag), 0, atol=1e-15)
    for phase in (1., -1., 1j):
        psi = (np.tensordot(tag, vacuum, axes=0) + phase * np.tensordot(vacuum, tag2, axes=0)) / np.sqrt(2)
        for axis in range(4):
            mat = np.moveaxis(psi, axis, 0).reshape(3, -1)
            np.testing.assert_allclose(mat @ mat.conj().T, np.eye(3)/3, atol=1e-15)


def test_full_spatial_fft_and_native_spectrum_on_81_basis_states():
    _, _, pair = exp.locations(cell())
    tags = [exp.local_tag(0, p) for p in pair]
    steps, _ = exp.rotations(np.array([[0, p] for p in pair]), np.array([.81, .90]))
    net = np.tile(np.eye(3), (12, 1, 1))
    net[list(pair)] = steps
    r, s = [np.kron(m, m) for m in steps]
    full = np.kron(r, s)
    n = 11
    for sign in (-1, 1):
        psi = (np.kron(tags[0].ravel(), exp.VACUUM.ravel()) +
               sign * np.kron(exp.VACUUM.ravel(), tags[1].ravel())) / np.sqrt(2)
        waits = []
        for _ in range(n):
            waits.append(psi)
            psi = full @ psi
        observed = exp.frequency_law(np.array(waits))
        analytic = exp.frequency_law(exp.native_history(net, pair, tags, sign, n))
        np.testing.assert_allclose(observed, analytic, atol=2e-15)
    g = np.arccos((np.trace(steps[0]) - 1) / 2)
    actual = np.sort(np.angle(np.linalg.eigvals(r)))
    np.testing.assert_allclose(actual, np.sort([0, 0, 0, g, g, -g, -g, 2*g, -2*g]), atol=2e-15)


def test_exchange_matches_whole_local_twin_site_swap():
    vac = exp.VACUUM.ravel()
    tag = exp.local_tag(0, 1).ravel()
    swap = np.eye(81).reshape(9, 9, 81).swapaxes(0, 1).reshape(81, 81)
    pulse = expm(-1j * np.pi/4 * (swap - np.eye(81)))
    phase = np.exp(2j * np.pi/4)
    lhs = pulse @ np.kron(tag, vac)
    rhs = ((1+phase)*np.kron(tag, vac) + (1-phase)*np.kron(vac, tag)) / 2
    np.testing.assert_allclose(lhs, rhs, atol=1e-15)
    np.testing.assert_allclose(pulse @ np.kron(vac, vac), np.kron(vac, vac), atol=1e-15)


def test_joint_receipts_and_held_gap_on_all_boards():
    receipt = json.loads(Path(__file__).with_name("results.json").read_text())
    for records in receipt["laboratories"].values():
        for key, board in (("1", cell()), ("20", federation(0)), ("320", federation(2))):
            rec = records[key]
            bank = exp.unpack_counts(rec["swap"])
            assert exp.pack_counts(bank) == rec["swap"] and len(bank) == len(board.seams)
            steps, angles = exp.rotations(np.array(board.seams), exp.contrasts(bank))
            net, _ = exp.period(board, steps, angles)
            near = rec["near"]
            g = np.arccos((np.trace(net[near], axis1=1, axis2=2)-1)/2)
            for x, value in zip(near, g, strict=True):
                lo, hi = rec["spin_returns"][str(x)]["angle_interval"]
                assert lo < value < hi
            test = rec["conditional_spectral_test"]
            intervals = [spec["target"] for spec in test["held"].values()]
            for lo, hi in intervals:
                assert test["empty_open_interval"][0] < lo < hi < test["empty_open_interval"][1]
            for mode, diag in (("even", True), ("odd", False)):
                signs = np.array(rec["native"][mode]["spatial_signs"]["0"]["draws"])
                assert np.trace(signs) == (exp.SPATIAL_SHOTS if diag else 0)
                assert all(raw["draws"][2] == 0 for raw in rec["native"][mode]["addresses_a_b_other"].values())
            assert rec["native_even_odd_tv"] == 0 and rec["native_count_comparison"]["simultaneous_tv_interval"][0] == 0
            assert np.argmax(rec["distant_material"]["temporal"]["draws"]) == 0
        control = records["1"]
        assert control["exchange_count_comparison"]["simultaneous_tv_interval"][0] > .35
        assert all(arm["addresses_a_b_other"]["1"]["draws"][2] > .8 * exp.SPATIAL_SHOTS
                   for arm in control["changed_exchange"].values())
        assert np.argmax(records["1_uniform"]["native"]["even"]["temporal"]["draws"]) == 0
