"""Independent single-mode, static-mode and trace checks."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.local_response.energy.measure import (
    HERE,
    bounds,
    infer,
    pulse,
)


def test_modes_and_stationary_background():
    lam = np.array([0.0, 0.01, 0.19, 3.1, 5.0, 9.0])
    angle = np.arccos(1 - lam / 18)
    t = np.arange(2 * pulse.ORDERS + 1)[:, None]
    data = np.rint(np.cos((t + 0.5) * angle) / np.cos(angle / 2) * pulse.DIVISIONS)
    predicted = infer(data)
    expected = np.sqrt(lam * (1 - lam / 36)) / 2
    assert np.max(abs(predicted - expected)) < sum(bounds())
    assert predicted[0] == 0
    np.testing.assert_allclose(
        infer(data + pulse.DIVISIONS), predicted, atol=1e-12, rtol=0
    )


def test_six_signed_seams_and_chart_total():
    result = json.loads((HERE / "energy.json").read_text())
    receipt = json.loads((HERE.parent / "readings.json").read_text())
    assert result["counter_sha256"] == receipt["counter_sha256"]
    rows = result["readings"]
    assert [v["seam"] for v in rows] == receipt["seams"]
    assert all(abs(v["pulse"] - v["direct"]) < sum(bounds()) for v in rows)
    assert abs(sum(v["pulse"] for v in rows) - result["six_pulse_sum"]) < 1e-10
    assert np.ptp([v["pulse"] for v in rows]) > 2 * sum(bounds())
    assert 2741.05664 < result["whole_chart_mode_sum"] < 2741.05665
