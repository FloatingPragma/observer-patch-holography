"""Full cross-seam Gram and all real fixed-population tangent directions."""

import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.passive.spectrum import (
    EPSILON,
    REFERENCE,
    analyze,
    channel,
    frame,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "spectrum.json").read_text())
UNIT = np.asarray(DATA["unit_gram"])


def test_full_gram():
    passive = json.loads((HERE / "readings.json").read_text())
    assert DATA["run"] == passive["run"] and DATA["epsilon"] == EPSILON
    gram, root = frame(UNIT)
    assert gram.shape == (21, 21)
    assert np.linalg.eigvalsh(gram).min() > 1e-10
    np.testing.assert_allclose(root.T @ root, gram, atol=1e-13, rtol=0)
    assert np.all(gram > 0.8)
    # Recover each swap magnitude from a separate, localized material parity.
    for e in range(5):
        for j, q in enumerate((1, -1, 4, -4)):
            F = 2 * (52 - passive["rows"][f"port{e}_q{abs(q)}"]["local"])
            assert abs(gram[0, 1 + e + 5 * j] - F) < 2e-10


def test_entire_real_tangent_and_phase_control():
    channel_on, _ = channel(UNIT)
    ref = channel_on(REFERENCE)
    assert np.linalg.eigvalsh(ref).min() > 1e-11
    assert np.max(abs(ref.imag)) < 1e-14
    seen = 0
    for i in range(10):
        for j in range(i):
            a = np.zeros_like(REFERENCE)
            a[i, j] = 1
            derivative = channel_on(a + a.T)
            np.testing.assert_allclose(
                derivative.conj().T, derivative, atol=1e-14, rtol=0
            )
            assert abs(derivative.real).max() < 1e-14
            if abs(derivative.imag).max() > 1e-12:
                seen += 1
                # Turning the input phase by pi/2 leaves this real tangent.
                other = channel_on(1j * (a - a.T))
                assert abs(other.real).max() > 1e-9
    assert seen == 10


def test_both_signs():
    # Agreement with the receipt and between signs up to rounding of any platform's BLAS.
    result = analyze(UNIT)
    np.testing.assert_allclose(result["spectrum"], DATA["spectrum"], atol=1e-11, rtol=0)
    assert abs(sum(result["spectrum"]) - 1) < 1e-11
    assert abs(result["reference"] - DATA["reference"]) < 1e-11
    assert result["rows"].keys() == DATA["rows"].keys()
    for name, row in result["rows"].items():
        for k, v in row.items():
            assert abs(DATA["rows"][name][k] - v) < 1e-11
        assert abs(row["plus"] - row["minus"]) < 1e-11
        assert row["plus"] <= result["reference"] + 1e-11
    assert result["reference"] - result["rows"]["even"]["plus"] > 1e-7
