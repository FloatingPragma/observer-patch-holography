"""Finite checks of the radius-two experiment and its domain."""

import json
import math

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.area import (
    aperture as s,
)


@pytest.fixture(scope="module")
def data():
    out = s.study()
    assert out == json.loads((s.HERE / "aperture.json").read_text())
    return out


def test_opening(data):
    assert (
        data["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    assert data["public"]["injective_fields"] == 348
    _, fields, _ = s.opening()
    for i, k, d, e in data["public"]["one_internal_link_pairs"]:
        assert d - e == 1
        assert fields[i][9] == 0 and fields[k][9] == 3
        for j in s.LABELS:
            assert s.theory(fields[i], j) == s.theory(fields[k], j)


def test_stopping_does_not_count_full_amplitudes_twice(data):
    # Independently evaluate the coherent survival and the sharply monitored kernel.
    reg, words, _ = s.opening()
    inside = [reg["sites"].index(i) for i in data["inside"]]
    outside = [reg["sites"].index(i) for i in data["outside"]]
    for case in data["trials"]["-4"]:
        u = s.transfer(reg, words[case["field"]], -4)
        k = u[np.ix_(inside, inside)]
        t = u[np.ix_(inside, outside)]
        assert np.linalg.norm(np.linalg.matrix_power(k, 8), 2) < 0.9
        # A coarse projection and the sharp protocol share the mean, though
        # powers and squared magnitudes cannot be interchanged.
        assert abs(np.linalg.norm(t, "fro") ** 2 - case["flux"]) < 1e-11
        assert np.linalg.norm(abs(k @ k) ** 2 - (abs(k) ** 2) @ (abs(k) ** 2)) > 0.01
        assert np.linalg.norm(np.linalg.matrix_power(k, 256), "fro") ** 2 < 1e-8
        assert abs(case["estimated_volume"] - 8) < 0.00001
        assert abs(case["estimated_flux"] - case["flux"]) < 7 * s.EPS


def test_contrast_and_reciprocal(data):
    values = data["intercept_J_B"]
    assert values["-4"][2] == 0 and values["-4"][1] < -0.00498
    assert values["4"][1] > 0
    assert values["3"][1] == 0
    assert values["0"] == [2.25, 0, 0]
    _, a, b = values["opposite_charge_average"]
    assert a < 0 and b < 0 and abs(b / a) * math.log(4 / 3) > 0.51
    # Neutral probes distinguish one transmission opportunity from two sharing a parent.
    assert (len(data["cut"]) * 0.5 - values["0"][0]) == 0.25


def test_reserved_single_loads(data):
    for cohort in data["mixtures"].values():
        estimate = s.read_guard(data["trials"]["-4"], cohort["entrances"])
        assert np.max(abs(estimate - cohort["held"])) < 0.00043
    # Wrong carrier fails the B=0 calibration orientation.
    with pytest.raises(AssertionError):
        s.read_guard(data["trials"]["4"], data["mixtures"]["reference"]["entrances"])


def test_entropy_cost_of_omitting_the_centre(data):
    exts = []
    for group in data["public"]["archive_cell_external_masses"]:
        w = np.array(group) / sum(group)
        exts.append(-w @ np.log(w))
    assert abs(math.log(4 / 3) + exts[2] - exts[0] + math.log(2) / 6) < 1e-13
