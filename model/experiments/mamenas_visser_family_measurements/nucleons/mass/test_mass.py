"""Independent checks of the energy switch, the workload calibration and the colour control."""
from fractions import Fraction
import json

import numpy as np
import pytest

from . import __main__ as assay
from .. import measure, sphere

DATA = json.loads(assay.RECEIPT.read_text())
ARCHIVE = json.loads(sphere.EXCERPT.read_text())


def test_geometry_battery_swap_conserves_all_energy_offsets():
    for b in (-3, 0, 3):
        states, u = assay.meter_permutation(b)
        for baryon_rest_baseline in (-100, 0, 287):
            energy = np.diag([baryon_rest_baseline + k - (1-g)*d*b for g, d, k in states])
            np.testing.assert_array_equal(u.T @ energy @ u, energy)
            np.testing.assert_array_equal(u @ u, np.eye(len(states)))
        assert np.all(u.sum(axis=1) == 1)


def test_geometry_threshold_and_capture_are_opposite_meter_readings():
    for lab in DATA["labs"]:
        for scans in lab["breakup"].values():
            for label in ("native_intact", "native_product", "contact_product", "contact_separated"):
                for k in range(7):
                    counts = np.array(scans[label]["work_scan"]["breakup"][str(k)]["geometry_battery_counts"])
                    assert counts[1, k] == assay.SHOTS
            intact = scans["contact_intact"]["work_scan"]
            assert [intact["breakup"][str(k)]["readings"]["transferred"] for k in range(7)] == (
                [0]*3 + [assay.SHOTS]*4)
            assert intact["breakup"]["3"]["readings"]["work_drawn_per_enrollment"] == 3
            assert intact["capture"]["0"]["readings"]["work_drawn_per_enrollment"] == -3
            assert scans["reversed_contact"]["work_scan"]["breakup"]["0"]["readings"]["work_drawn_per_enrollment"] == -3
            erased = scans["contact_erased"]["work_scan"]["breakup"]["3"]["readings"]
            assert erased["paid_fraction_interval"][0] < 1/9 < erased["paid_fraction_interval"][1]


def test_joint_and_independent_fragments_are_the_same_native_history():
    tape = sphere.steps(ARCHIVE)
    word = sphere.first_word(ARCHIVE)
    faces, _ = sphere.selected_sites(word)
    for ordered_tape in (tape, list(reversed(tape))):
        for sites in faces.values():
            direct = assay.full_face_replay(ordered_tape, word, sites)
            fragments = assay.public_frame(ordered_tape, word, sites)
            np.testing.assert_allclose(direct, fragments, rtol=0, atol=3e-13)
            np.testing.assert_allclose(fragments.conj().T @ direct, np.eye(27), rtol=0, atol=3e-13)


def test_counts_contain_exact_maintenance_and_three_axis_predictions():
    tape = sphere.steps(ARCHIVE)
    word = sphere.first_word(ARCHIVE)
    faces, _ = sphere.selected_sites(word)
    word += [h["peer_sector"] for h in ARCHIVE["peers"]]
    for k, sites in faces.items():
        exact_sum = sum((2 * (Fraction(4, 9) if word[a] != word[b] else Fraction(8, 27))
                         for a, b, _, _ in tape if a in sites or b in sites), Fraction())
        assert exact_sum == {"1": Fraction(640, 27), "2": Fraction(608, 27)}[k]
        exact_angle = 0.
        for a, b, labels, _ in tape:
            active = 4/9 if word[a] != word[b] else 8/27
            for endpoint in (a, b):
                if endpoint in sites:
                    turn = measure.turns(labels, True)[word[endpoint]]
                    exact_angle += active * np.arccos(np.clip((turn.trace().real - 1)/2, -1, 1))
        for lab in DATA["labs"]:
            for run in ("archived_word", "complement"):
                lo, hi = lab["workload"]["runs"][run]["faces"][k]["sum_phi"][1:]
                assert lo <= exact_sum <= hi
            lo, hi = lab["workload"]["runs"]["archived_word"]["faces"][k]["sum_endpoint_angles"][1:]
            assert lo < exact_angle < hi
    for lab in DATA["labs"]:
        for reading in lab["workload"]["calibration"].values():
            assert reading["held_neutron_MeV"][1] > assay.NEUTRON + 5*assay.NEUTRON_U
            assert reading["held_neutron_MeV"][0] == pytest.approx(assay.PROTON*reading["neutron_over_proton"][0])


def test_diagonal_and_independent_colour_frames_are_distinguished():
    sym = DATA["symmetry"]
    assert sym["common_determinant_vector_max_error"] < 1e-13
    for lab in sym["paid_work_readers"]:
        assert all(lab[key]["transferred_with_battery_change"] == assay.SHOTS
                   for key in ("common_frame", "independent_frames_publicly_undone"))
        lo, hi = lab["independent_hidden_frames"]["paid_fraction_interval"]
        assert lo < 1/27 < hi

