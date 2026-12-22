import copy
import json
from itertools import product

import numpy as np
import pytest

from model.experiments.mamenas_visser import defect_field
from model.experiments.mamenas_visser_family_measurements.charged_leptons import __main__ as experiment


@pytest.fixture(scope="module")
def saved():
    return json.loads(experiment.RECEIPT.read_text())


def test_signed_measurements_on_a_direct_position_space_sheet():
    size = 8
    k = (0, -1, 0)
    coords = np.indices((size,)*3)
    mode = np.exp(2j*np.pi*np.tensordot(k, coords, axes=(0, 0))/size)/size**1.5
    for sector, routed in product((0, 1), (False, True)):
        coin, gap = experiment.coin_at(.3, sector)
        sheet = np.zeros((*mode.shape, 4), dtype=complex)
        sheet[..., 0] = mode
        sheet = defect_field.sheet_step(sheet, coin, routed=routed)
        sheet = defect_field.sheet_step(sheet, coin, routed=routed, reverse_order=True)
        amplitude = np.vdot(mode, sheet[..., 0])
        angle = 2*np.pi/size if routed else 0.
        assert abs(amplitude.real - np.cos(2*gap)*np.cos(2*angle)) < 2e-12
        expected = np.linalg.matrix_power(defect_field.fourier_step(size, k, coin, routed=routed), 2)
        # The prescribed reverse ordering changes this matrix at nonzero momentum and gap.
        reverse = defect_field.fourier_step(size, k, coin, routed=routed, reverse_order=True)
        correct = reverse @ defect_field.fourier_step(size, k, coin, routed=routed)
        np.testing.assert_allclose(correct[0, 0], amplitude, atol=2e-12)
        if routed:
            assert np.linalg.norm(correct-expected) > 1e-4


def test_moving_fit_is_independent_of_rest_and_contains_the_finite_fit(saved):
    for lab in saved["labs"]:
        for size, mesh in lab["meshes"].items():
            windings = lab["momentum_receivers"][size]["magnitudes_in_lot_order"]
            assert windings == [1, 2, 3]
            for name, group in mesh.items():
                audit = group["axial_finite_mesh_audit"]
                for row in group["appointments"]:
                    assert all(str(k) in row["moving_banks"] for k in (1, 2, 3))
                    poisoned = dict(row["moving_banks"], **{"0": {"draws_by_direction_mode_and_sign": []}})
                    rebuilt = experiment.moving_fit(poisoned, row["chart_time"], windings)
                    for key, expected in (("intercept", audit["noiseless_intercept"]),
                                          ("speed_squared", audit["noiseless_speed_squared"])):
                        lo, hi = rebuilt[key]["interval"]
                        assert lo <= expected <= hi
                    for bank in (*row["moving_banks"].values(), *row["held_rest_banks"].values()):
                        assert np.sum(bank["draws_by_direction_mode_and_sign"]) == experiment.SHOTS
                    rest = row["held_signed_rest_frequencies"]
                    for sign, measured in zip((-1, 1), rest, strict=True):
                        lo, hi = measured["interval"]
                        assert lo <= sign*group["from_seam_gap_per_chart_time"] <= hi
                if name == "onsite_first":
                    assert abs(audit["noiseless_speed_squared"]) < 1e-9
                if name == "routed_zero_booking":
                    assert abs(audit["noiseless_intercept"]) < 1e-9
    # A changed moving-mode measurement does change the inferred mass.
    original = saved["labs"][0]["meshes"]["128"]["routed_first"]["appointments"][1]
    broken = copy.deepcopy(original["moving_banks"])
    broken["1"] = broken["3"]
    assert experiment.moving_fit(broken, .25, windings)["intercept"]["fit"] > 10


def test_source_budget_and_sector_gap_discriminator(saved):
    assert abs(saved["local_launch_mismatch"]["0"]["raw"] - saved["local_launch_mismatch"]["1"]["raw"]) < .001
    for lab in saved["labs"]:
        assert sum(lab["bits"]) == lab["reunion"]["traveller"]
        for mesh in lab["meshes"].values():
            first, second, native = (mesh[name]["appointments"][1]
                                     for name in ("routed_first", "routed_second", "onsite_first"))
            assert first["per_station_booked_squared_mismatch_sum"] == second["per_station_booked_squared_mismatch_sum"]
            assert first["accepted_ticks"] == native["accepted_ticks"] == second["accepted_ticks"]
            assert first["moving_fit"]["rest_frequency_interval"][0] > second["moving_fit"]["rest_frequency_interval"][1]
            assert "inertial_mass_hbar_one" not in native["moving_fit"]
