"""Independent state-vector and chemical-reference checks on the two-source spectrum."""

import json

import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.sector_scale import measure


def test_terminal_projectors_and_unobservable_rest_offset():
    receipt = json.loads((measure.HERE / "readings.json").read_text())
    chart = measure.aperture()
    for label, spectator, changed in (
        ("one_lower", 4, False),
        ("two_lowers", 5, False),
        ("two_lowers_contact_control", 5, True),
    ):
        h, a, b, _ = measure.setting(chart, spectator, changed)
        h = np.array(h, dtype=float)
        v = np.zeros(len(h))
        v[[a, b]] = 1 / np.sqrt(2)
        # Either sign reverses upon changing the exposure sign. An arbitrary
        # constant per occupied weak constituent leaves every outcome invariant.
        for offset in (0, 13):
            for direction in (1, -1):
                amplitudes = expm(-1j * direction * (h + 4 * offset * np.eye(len(h))) / 16) @ v
                p = abs(amplitudes[a] + 1j * amplitudes[b])**2 / 2
                m = abs(amplitudes[a] - 1j * amplitudes[b])**2 / 2
                expected = receipt["panels"][label]["born_plus_minus"][::direction]
                np.testing.assert_allclose([p, m], expected, atol=5.1e-13, rtol=0)
                assert 0.0009 < 1 - p - m < 0.0011
    p = (1 + np.sin(1 / 16)) / 2
    np.testing.assert_allclose(receipt["neutral_clock"]["born_plus_minus"], [p, 1 - p],
                               atol=5.1e-13, rtol=0)


def test_source_reference_alternatives_and_interaction():
    data = json.loads((measure.HERE / "readings.json").read_text())
    rows = data["chemical_reference"]["constraints"]
    mat = sp.Matrix(list(rows.values()))
    b, g = sp.symbols("B g", real=True)
    ref = sp.Matrix([0, 0, g, g - b, 1])
    shifted = sp.Matrix([0, 1, g + 1, g + 2 - b, 1])
    assert mat.rank() == 4 and mat * ref == mat * shifted
    assert all((sp.Matrix([row]) * ref)[0] == b for name, row in rows.items() if "birth" in name)
    assert data["panels"]["one_lower"]["contact_part"] == "1"
    assert data["panels"]["two_lowers"]["contact_part"] == "0"
    assert data["panels"]["two_lowers_contact_control"]["contact_part"] == "1"
    lower, upper = data["spectator_hop_shift_per_neutral_gap_99pct"]
    assert lower < -1 < upper < 0
