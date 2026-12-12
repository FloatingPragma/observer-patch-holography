"""Work checks, causal control and the finite spectral bound."""

from fractions import Fraction
import json
import numpy as np
import pytest

pytest.importorskip(
    "science.gateway_clock.gateway", reason="Requires the Collider checkout"
)
pytestmark = pytest.mark.collider

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower.budget import (  # noqa: E402
    read as b,
)


def test_work_and_windows():
    record = b.run()
    saved = json.loads((b.HERE / "readings.json").read_bytes())
    assert record["exact_score"] == saved["exact_score"]
    a, c = map(Fraction, record.pop("exact_score"))
    saved.pop("exact_score")
    b.r.check(record, saved)
    assert abs(record["score"] - float(a) - np.sqrt(3) * float(c)) < 1e-14
    for name, data in record["records"].items():
        s = b.light.CASES[name][0]
        for red in (True, False):
            m = 1 / 3 if red else 1
            expected = (
                2
                / 9
                * np.mean([(4 * i) ** 2 * (1 + m * np.sign(i) * b.r.S) / 2 for i in s])
            )
            np.testing.assert_allclose(
                data["red" if red else "blue"], expected, rtol=1e-13
            )
    for row in record["rows"]:
        assert row["all_scaled"][row["inward_index"]] < 0
        assert row["uniform_4R_scaled"] < 0


def test_spectral_return_bound():
    # Temporal Gram matrix in the first torus size allowing the polynomial identity.
    for t in (8, 32):
        side = t + 3
        i, j = np.mgrid[:side, :side] * np.pi / side
        lam = 4 * (np.sin(i) ** 2 + np.sin(j) ** 2 + np.sin(i - j) ** 2)
        weight = lam * (8 - lam) ** 2 / 24
        phase = 2 * np.arcsin(np.sqrt(lam) / 6)
        a = np.exp(1j * np.outer(phase, np.arange(t)))
        gram = a.conj().T @ (weight.reshape(-1, 1) * a) / side**2
        np.testing.assert_allclose(np.diag(gram), 1, atol=1e-13)
        assert 1 < np.linalg.eigvalsh(gram)[-1] < 68
