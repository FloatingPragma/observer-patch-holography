import json

import numpy as np
from scipy.linalg import expm

from . import __main__ as run
from . import detector as d


def test_battery_ramsey_on_a_tensor_product_measures_the_full_dilated_vertex():
    charged = np.array([0.08, 0.21, 0.38])
    omega = np.array([0.0, 0.11, 0.32])
    z = np.exp(-1j * charged / d.MESH)
    bare = (charged[:, None] + omega).ravel()
    jump = np.zeros((len(bare), len(bare)))
    for i in range(3):
        for j in range(3):
            if i != j:
                for k in (1, 2):
                    a, b = 3 * i, 3 * j + k
                    jump[a, b] = jump[b, a] = d.G / np.sqrt(2)
    step = expm(-1j * jump / d.MESH) @ np.diag(np.exp(-1j * bare / d.MESH))
    sample = d.driven(z, omega, (1,))[1]
    trap = 0
    battery = d.BATTERY + bare[trap] - bare
    nb = len(battery)
    # Each product basis vector has a charged/neutral coordinate and a
    # separate battery coordinate. This experiment has nondegenerate levels.
    isometry = np.eye(nb**2, dtype=complex)[:, np.arange(nb) * (nb + 1)]
    projector = isometry @ isometry.conj().T
    full = np.eye(nb**2) - projector + isometry @ step @ isometry.conj().T
    total = (bare[:, None] + battery).ravel()
    np.testing.assert_allclose((total[:, None] - total) * full, 0.0, atol=5e-15)
    np.testing.assert_allclose(full.conj().T @ full, np.eye(nb**2), atol=1.0e-13)
    ket = np.linalg.matrix_power(full, d.MESH) @ isometry[:, trap]
    pointer = (1 + np.sin(d.DELAY * (d.BATTERY - battery))) / 2
    joint_plus = abs(ket.reshape(nb, nb)) ** 2 @ pointer
    predicted = d.joint_pointer_probabilities(sample, charged, omega, (0, 0), 0, True)
    np.testing.assert_allclose(joint_plus, predicted[0, :, :, 0].ravel(), atol=1.0e-13)
    np.testing.assert_allclose(
        predicted[0].sum(axis=2), sample.kept[:, :, 0], atol=1.0e-15
    )


def test_clock_derived_resonances_and_off_shell_control():
    z = np.exp(-1j * np.array([0.11, 0.22, 0.51]) / d.MESH)
    omega, gaps = d.mode_menu(z, np.array([0.05, 0.07]), True)
    cold = d.cold_starts()
    starts = cold + [(j, 3 + b) for b, (_, j, _) in enumerate(gaps)]
    panels, proof = d.passive(z, omega, starts)
    assert len(proof["resonant_connections"]) == 3
    assert proof["unitary_commutator_largest_component"] < 1.0e-14
    for panel in panels.values():
        assert np.count_nonzero(panel.kept[1:, 1:, 0]) == 0
        np.testing.assert_allclose(
            (panel.kept + panel.refused).sum(axis=(0, 1)), 1.0, atol=2e-11
        )
        for n, (i, j, _) in enumerate(gaps):
            assert panel.kept[j, 3 + n, i] > 0.02
            np.testing.assert_allclose(
                panel.kept[i, 0, 3 + n], panel.kept[j, 3 + n, i], atol=1e-11
            )
    detuned = omega.copy()
    detuned[3:] += 2e-7
    _, info = d.passive(z, detuned, cold)
    assert info["resonant_connections"] == []


def test_every_launch_and_all_blind_control_decisions():
    rec = json.loads((run.HERE / "results.json").read_bytes())
    for label, trial in rec["readings"].items():
        for lab in trial["stations"]:
            if label != "L13_direct":
                pilot = lab["long_neutral_pilot"]
                assert len(pilot["short_grid_overlap_pair_and_zero_based_mode"]) == 1
                assert pilot["long_grid_overlap_pair_and_zero_based_mode"] == []
                assert pilot["minimum_measured_grid_separation"] > 0
                assert pilot["matched_beat_overlap"] == [True, True, True]
            for name, banks in lab["arms"].items():
                for cut, bank in banks.items():
                    for r in bank["terminal_records"]:
                        counts = np.array(
                            r["accepted_refused__tag__no_soft_resolved__Yplus_minus"]
                        )
                        assert counts.shape == (2, 3, 3, 2) and counts.min() >= 0
                        assert (
                            counts.sum()
                            == sum(r["mode_counts_including_refusals"])
                            == d.SHOTS
                        )
                    readings = bank["readings"]
                    if label == "L13_direct":
                        assert lab["order"] is None and "refused" in readings
                        continue
                    assert lab["order"] == [1, 2, 0]
                    point = readings["light_uphill_resolved_pair"]
                    if name.startswith("cold_passive") or name == "passive_matched":
                        assert point["shots"] == 0
                    elif name.endswith("inert_pointer"):
                        assert point["interval"][0] <= 0 <= point["interval"][1]
                    else:
                        assert point["interval"][0] > 0
                    if name == "passive_matched":
                        for edge in ("0>1", "0>2", "2>1"):
                            assert (
                                readings["resolved_emission_edges"][edge]["interval"][0]
                                > 0.01
                            )
                        for x in readings["resonant_absorption"].values():
                            assert (
                                x["fraction_of_launches"] > 0.01
                                and x["interval"][0] <= 0 <= x["interval"][1]
                            )
                    if name == "cold_smooth_grid" and cut == "192":
                        assert 0 < point["fraction_of_launches"] < 0.005
