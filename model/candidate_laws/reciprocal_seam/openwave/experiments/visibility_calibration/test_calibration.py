"""Independent checks including data from clocks, alternate bases and perturbed observations."""

import json
import numpy as np
import pytest

from .infer import Inference, gram
from .measure import HERE, prepare, matrices, evaluate
from .followup import run


def readings():
    return json.loads((HERE / "visibility.json").read_text())


def test_two_unrelated_spectra_with_the_same_one_wait_data():
    rng = np.random.default_rng(303)
    u, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    x = np.array([0.0, 0.0, 0.005, 0.012, 0.013, 0.019])
    first = (u * x) @ u.T
    for t in (0.04, 0.12):
        phi = 2 * np.arctan(x / t)
        second = (u * (2 * t * np.sin(phi))) @ u.T
        m = Inference(first, np.trace(second), 1e-12)
        np.testing.assert_allclose(m.scale, t, atol=2e-14)
        np.testing.assert_allclose(m.angles, phi[2:], atol=2e-14)
        np.testing.assert_allclose(m.next, second, atol=2e-14)
        np.testing.assert_allclose(m.dc, u[:, :2] @ u[:, :2].T, atol=2e-14)
    with pytest.raises(ValueError):
        Inference(first, 4 * np.trace(first) + 0.001, 1e-12)


def test_electrical_reversal():
    x, _, _ = matrices(readings())
    a = np.arange(len(x)) % 2 * 2 - 1
    i, j = np.triu_indices(len(x), 1)
    got = gram(
        np.exp(-x.diagonal()),
        np.exp(-x.diagonal()[i] - x.diagonal()[j] + 2 * x[i, j]),
        -a[i] * a[j],
    )
    np.testing.assert_allclose(got, a[:, None] * x * a, atol=1e-15)


def test_remaining_words_and_ground():
    data = readings()
    s, c, d = prepare()
    assert [list(e) for e in s.seams] == data["seams"]
    x, y, _ = matrices(data)
    estimate = Inference(x, np.trace(y), 1.16e-10)
    # Independent voltage projection by QR of the cycle matrix with one face omitted.
    q, _ = np.linalg.qr(c[:, 1:])
    np.testing.assert_allclose(estimate.dc, np.eye(len(x)) - q @ q.T, atol=3e-11)
    answers = evaluate(data, d)
    saved = json.loads((HERE / "assessment.json").read_text())
    assert answers["target"] == saved["target"]
    assert answers["predicted"] == answers["observed"] == saved["observed"]
    assert answers["max_complex_overlap_error"] < 4e-9
    assert answers["max_normalized_pulse_error"] < 8e-10
    assert answers["max_static_error"] < 3e-11
    assert answers["skipped_second_error"] > 0.006
    assert answers["warm_phase_error"] > 1
    assert answers["scale_interval"][0] < 1 / 12 < answers["scale_interval"][1]
    assert abs(answers["single_scale"] - 1 / 12) < 1e-9


def test_one_phase_separates_noise():
    result = run()
    assert result["one_second_wait"]["settings"] == 2485
    assert result["one_second_wait"]["edge"] == [37, 78]
    assert result["one_second_wait"]["overlap_error"] < 3e-8
    assert result["unused_pairs"] == 3081
    assert result["unused_max_error"] < 2e-11
    assert result["warm_corrected_error"] < 2e-7
    assert abs(result["noise_factor"] - 1.25) < 1e-7
    assert result["conversion"]["held_spatial_operator_error"] < 1e-9
    assert abs(result["conversion"]["action"] - 18) < 1e-6
