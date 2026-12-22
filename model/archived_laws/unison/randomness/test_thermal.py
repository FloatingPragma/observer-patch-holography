"""Independent checks of thermal readout and stopped likelihoods."""

import json
from pathlib import Path

import numpy as np

from .. import observer, reader
from . import thermal


def test_dense_one_pass_with_known_transfer():
    k, s, h = 4.7, 1 / 12, thermal.H
    root = np.sqrt(k)
    noise = np.array([1 / s, s * k / 4, 1 / (2 * s), s / 2, 1 / s])
    # Columns are initial x,p then first imprecision and kick, rate noise
    # and kick, closing imprecision. Closing recoil affects only later passes.
    x, p, e, b, eta, zeta, c = np.eye(7)
    mid = p - h * k * x / 2 + b
    rows = np.stack((root * x + e, mid + eta, root * (x + h * mid + zeta) + c))
    M = rows[:, :2]
    R = (rows[:, 2:] * noise) @ rows[:, 2:].T
    report, drive = np.array([1.2, -0.9, 1.7]), 0.47
    resid = report - drive * np.array([0, 1, root * h])
    data = (
        np.array([[0.0, k]]).ravel(),
        report[:1, None],
        report[2:, None],
        np.array([[0, report[1]]]),
        np.array([[drive]]),
        s,
    )
    G, rhs = thermal.information(*data)
    np.testing.assert_allclose(G[1], M.T @ np.linalg.solve(R, M), atol=1e-14)
    np.testing.assert_allclose(rhs[1], M.T @ np.linalg.solve(R, resid), atol=1e-14)
    assert G[0, 0, 0] == 0
    np.testing.assert_allclose(G[0, 1, 1], 2 * s)


def test_full_stopped_likelihood_against_forward_filter():
    log, tape, _, _ = observer.receive(0)
    inp = reader.basis_inputs(log, tape, reader.verify(log, tape)[0])
    static = reader.score(**inp)["contrast_cost"]
    previous = 0
    for t in range(log["passes"] + 1):
        G, b = thermal.information(
            inp["k"], *(inp[name][:t] for name in ("y", "z", "p", "d")), inp["s"]
        )
        N, u = thermal.sufficient(G, b)
        if t == 0:
            assert thermal.summarize(N, u)["directions"] == 0
            continue
        result = thermal.summarize(N, u)
        assert result["expected_log_nominal_over_hotter"] > previous
        previous = result["expected_log_nominal_over_hotter"]
    # Increasing report length refines the same thermal experiment.
    hot = reader.score(**inp, opening_variance=thermal.HOT)["contrast_cost"]
    np.testing.assert_allclose(
        hot - static, result["log_nominal_over_hotter"], atol=1e-10
    )


def test_saved_intervals():
    observed = thermal.run()
    old = json.loads(Path(thermal.__file__).with_suffix(".json").read_text())
    assert len(old["rows"]) == len(observed["rows"]) == 6
    for row, expected in zip(observed["rows"], old["rows"], strict=True):
        assert row["receipt"] == expected["receipt"]
        np.testing.assert_allclose(row["interval95"], expected["interval95"], atol=1e-9)
    assert observed["pooled"]["directions"] == 4278
    assert observed["rows"][0]["interval95"][0] > thermal.V
    low, high = observed["pooled"]["interval95"]
    assert 0.5 < low < thermal.V < high < thermal.HOT


def test_rounding_keeps_thermal_comparison():
    from . import binned

    data = binned.run()
    saved = json.loads(Path(binned.__file__).with_suffix(".json").read_text())
    assert data["certificate"] == saved["certificate"]
    assert data["directions"] == 4278
    low, high = data["central95"]
    cold, nominal, hot = data["controls"]
    assert cold["compatible_analog"][0] > high
    assert hot["compatible_analog"][1] < low
    assert (
        low < nominal["compatible_analog"][0] < nominal["compatible_analog"][1] < high
    )
    for row, prior in zip(data["controls"], saved["controls"], strict=True):
        np.testing.assert_allclose(
            row["compatible_analog"], prior["compatible_analog"], rtol=1e-9
        )


def test_no_pass_and_overflow_are_not_measurements():
    import pytest
    from . import binned

    assert thermal.summarize(np.array([]), np.array([]))["directions"] == 0
    with pytest.raises(ValueError, match="tail"):
        binned.rounded(dict(lo=np.array([1.0]), hi=np.array([3.0])), 2, 2**-12, 0.25)
