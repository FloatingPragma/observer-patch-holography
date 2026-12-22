import json
import numpy as np
import pytest

from . import detectors as meter, __main__ as assay

DATA = json.loads((assay.HERE / "results.json").read_bytes())


def test_controlled_path_is_complete_and_fully_recording_it_differs():
    rng = np.random.default_rng(18)
    amp, _ = meter.selector(2 / 9, rng)
    service = meter.gate(0.04)
    p = np.outer(amp, amp.conj())
    ident = np.eye(3)
    full = np.kron(p, service) + np.kron(ident - p, ident)
    np.testing.assert_allclose(full.conj().T @ full, np.eye(9), atol=1e-13)
    spin = meter.Rotation.from_matrix(service).magnitude()
    computed = 1 + abs(amp) ** 2 * (np.exp(-1j * spin) - 1)
    np.testing.assert_allclose(meter.returns(amp, service), computed, atol=1e-13)
    for j, prob in enumerate(abs(amp) ** 2):
        assert abs(computed[j]) ** 2 == pytest.approx(
            1 - 4 * prob * (1 - prob) * np.sin(spin / 2) ** 2
        )
    direct = meter.returns(amp, service, False)
    np.testing.assert_allclose(direct, np.full(3, np.exp(-1j * spin)), atol=1e-13)
    # Storing the tag destroys a coherence even if every record says "returned".
    wave = np.ones(3) / np.sqrt(3)
    matched = np.outer(computed * wave, (computed * wave).conj())
    assert abs(matched[0, 1]) > 0.32
    assert np.diag(np.diag(matched))[0, 1] == 0


def test_daughter_classification_counts_all_refusals_and_fails_direct_control():
    for run in DATA["runs"].values():
        for mesh in run["meshes"].values():
            for lab in mesh["labs"]:
                d = lab["daughter"]
                assert d["role_by_outdegree"] == [1, 2, 0]
                for b in d["banks"].values():
                    assert all(sum(h) == meter.PAIR_SHOTS for h in b["counts"])
                    assert (
                        min(
                            b["counts"][i][6 + j] / meter.PAIR_SHOTS
                            for i, j in b["resolved_edges"]
                        )
                        > 0.38
                    )
                    # Finite off-resonant counts preclude extrapolating this role to exact stability.
                    assert sum(b["counts"][1][6 + j] for j in (0, 2)) > 0
    for lab in DATA["direct_control"]:
        assert lab["daughter"]["role_by_outdegree"] is None
    for v in DATA["persistent_tag_max_total_change"].values():
        assert v < meter.EDGE_CUT


def test_all_held_momenta_predict_host_and_the_physical_unit_is_fixed_once():
    for k, anchor_lab in enumerate(DATA["runs"]["L12"]["meshes"]["64"]["labs"]):
        anchor = anchor_lab["spectra"][2]["moving"][0]["mass"]
        for arm in DATA["runs"].values():
            for mesh in arm["meshes"].values():
                lab = mesh["labs"][k]
                assert lab["light_pulse"]["speed"] == 1
                for i in range(3):
                    s = lab["spectra"][i]
                    for held in s["moving"]:
                        lo, hi = held["interval"]
                        a, b = s["standing"]["interval"]
                        assert lo <= b and a <= hi
                    charge = lab["charge_spin"][i]
                    for q in (-1, 0, 1):
                        assert (
                            abs(charge[str(q)]["charge"] - q)
                            < charge[str(q)]["charge_radius"]
                        )
                    assert abs(abs(charge["spatial_spinor"]["phase"]) - np.pi) < 0.001
                    assert abs(charge["scalar_control"]["phase"]) < 0.001
                for role, x in lab["physical"].items():
                    measured = lab["spectra"][x["tag"]]["moving"][0]["mass"]
                    assert x["recoil"][0]["MeV_c2"] == pytest.approx(
                        assay.MUON_MEV * measured / anchor, rel=2e-7
                    )


def test_cold_pair_reservoir_has_a_null_and_its_rows_are_complete():
    z = np.exp(-1j * np.array([0.043, 0.002, 0.019]))
    no = meter.bath(z, 1, strength=0.0)
    for p in no.values():
        np.testing.assert_allclose(p[:, :3], np.eye(3), atol=1e-12)
        np.testing.assert_allclose(p[:, 3:], 0, atol=1e-12)


def test_relative_phase_is_checked_on_a_stationary_same_sector_pilot():
    zero, shifted = DATA["active_versus_idle_phase_check"]
    for row in (zero, shifted):
        for lab in row["pilot_labs"]:
            assert abs(lab["phase"] - row["active_arm_phase"]) < lab["phase_radius"]
    assert (
        shifted["light_and_upper_to_middle"][1]
        > zero["light_and_upper_to_middle"][1] + 0.05
    )
