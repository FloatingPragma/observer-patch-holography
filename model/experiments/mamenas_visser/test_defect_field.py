import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as mv

from . import defect_field as f
from .clock_bridge import phase_probe


def test_defect_decoder_intertwines_full_two_rail_channel_with_onsite_field():
    contrast, coin = f.rest_gate(8)
    _, modes = np.linalg.eigh(phase_probe(f.EDGE, contrast)[0][:3, :3])
    low, vacuum, high = np.pad(modes, ((0, 3), (0, 0))).T
    embedding = np.column_stack([np.kron(low, vacuum), np.kron(high, vacuum),
                                 np.kron(vacuum, low), np.kron(vacuum, high)])
    operators = mv.pair_kraus(mv.seam_kraus(f.EDGE, contrast))
    np.testing.assert_allclose(operators[0] @ embedding, embedding @ coin, atol=1e-12)
    for impossible in operators[1:]:
        np.testing.assert_allclose(impossible @ embedding, 0)
    for sector_word in ((1, 0), (0, 1), (1, 1)):
        word = np.kron(*(mv.SECTORS[i] for i in sector_word))
        np.testing.assert_allclose(word @ embedding, 0)
    for alpha in f.ALPHAS:
        np.testing.assert_allclose(alpha @ f.BETA + f.BETA @ alpha, 0)
    for i, one in enumerate(f.ALPHAS):
        for j, two in enumerate(f.ALPHAS):
            np.testing.assert_allclose(one @ two + two @ one, 2 * (i == j) * f.I4)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("routed", [False, True])
def test_entire_real_space_chart_agrees_with_fourier_and_inverts(reverse, routed):
    size = 6
    _, coin = f.rest_gate(size)
    rng = np.random.default_rng(350)
    sheet = rng.normal(size=(size, size, size, 4)) + 1j * rng.normal(size=(size, size, size, 4))
    out = f.sheet_step(sheet, coin, routed=routed, reverse_order=reverse)
    np.testing.assert_allclose(f.sheet_step(out, coin, routed=routed, reverse_order=reverse, inverse=True),
                               sheet, atol=1e-12)
    start, end = [np.fft.fftn(a, axes=(0, 1, 2)) for a in (sheet, out)]
    for k in np.ndindex(sheet.shape[:3]):
        matrix = f.fourier_step(size, k, coin, routed=routed, reverse_order=reverse)
        np.testing.assert_allclose(matrix @ start[k], end[k], atol=1e-12)


def test_detected_space_time_records_and_mesh_error():
    result = f.run()
    assert result == json.loads(f.RECEIPT.read_text())
    finite = result["real_space"]
    assert sum(finite["released_bits"]) == 4 < len(finite["released_bits"])
    assert abs(finite["hand_at_fourth_tick"]["angle"] - 1) < .002
    lo, hi = finite["independent_stock_calibration"]["phi_interval"]
    assert lo < finite["booked_contrast"]**2 < hi
    native, routed = finite["panels"]
    assert all(row["counts"] == [f.SHOTS, 0, 0] for row in native["readings"])
    assert routed["readings"][0]["home_corner_elsewhere"] == [0, .125, .875]
    assert routed["coherent_return_after_inverse"]["yes"] == f.SHOTS
    assert .4 < routed["return_with_intermediate_position_read"]["yes"] / f.SHOTS < .5
    assert routed["source_off_corner"]["yes"] == native["source_off_corner"]["yes"] == 0
    errors = []
    sampling = np.sqrt(np.log(2 * len(f.MESH_SIZES) * len(f.MODES) / .01) / (2 * f.SHOTS))
    for mesh in result["fourier_refinements"]:
        assert mesh["phase_time_interval"][0] <= 1 <= mesh["phase_time_interval"][1]
        errors.append(max(row["operator_error_at_one"] for row in mesh["modes"]))
        for row in mesh["modes"]:
            assert row["native_return"]["yes"] == f.SHOTS
            assert row["operator_error_at_one"] <= row["product_error_bound"] + 1e-12
            bank = row["routed_return"]
            assert abs(bank["yes"] / f.SHOTS - bank["born_probability"]) < sampling
            assert (abs(bank["yes"] / f.SHOTS - row["continuum_from_phase"]) <=
                    sampling + row["operator_error_at_one"] + row["clock_probability_allowance"])
    assert all(3.8 < a / b < 4.3 for a, b in zip(errors, errors[1:]))
    assert errors[-1] < .011
