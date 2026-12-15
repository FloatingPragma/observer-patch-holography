"""Compare each sign rate with the earlier pair calibration and null cuts with eigenvalues."""

import json
from math import log, sqrt
import numpy as np
import pytest
from . import ray_clocks as t


@pytest.fixture(scope="module")
def receipt():
    actual = t.report()

    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for name in a:
                check(a[name], b[name])
        elif isinstance(a, (float, list)):
            np.testing.assert_allclose(a, b, atol=2e-12, rtol=1e-10)
        else:
            assert a == b

    check(actual, json.loads(t.OUT.read_bytes()))
    return actual


def test_independent_pair_calibration_and_rim(receipt):
    historical = json.loads(t.h.OUT.read_bytes())
    for label in ("group", "homes", "manifest_sha256"):
        assert historical[label] == receipt[label]
    for key, row in receipt["rows"].items():
        radii = (1 / 3, 0, 0.6) if key == "shift" else (0, 0.6, -0.6)
        unit = dict(
            x=[1, 0, 0],
            y=[0, 1, 0],
            z=[0, 0, 1],
            twin=[1 / sqrt(2), 1 / sqrt(2), 0],
            shift=[1, 0, 0],
        )[key]
        target = np.array([np.r_[0.5, 0.5 * r * np.array(unit)] for r in radii])
        hidden = np.tile(target / 2, (1, 2))
        for pair, result in row["pairs"].items():
            matrix = np.array(historical["pairs"][pair]["columns"])
            np.testing.assert_allclose(hidden @ matrix.T, result["signs"], atol=1e-12)
            np.testing.assert_allclose(result["coordinates"], target, atol=1e-12)
            assert result["inverse_error_gain"] < 254
            # Relative to K at C, the two roots of det(K - a C) determine the null legs.
            k = np.einsum("ki,ijl->kjl", target, t.h.r.PAULI) / 2
            c = k[0]
            for x, ends in zip(k[1:], result["contacts"], strict=True):
                np.testing.assert_allclose(2 * np.linalg.eigvalsh(x), ends, atol=2e-13)
                roots = np.linalg.eigvals(np.linalg.solve(c, x))
                np.testing.assert_allclose(roots.imag, 0, atol=1e-13)
                assert min(roots.real) > 0
                assert log(max(roots.real) / min(roots.real)) / 2 == pytest.approx(
                    result["half_baseline"]
                )
            np.testing.assert_allclose(result["from_c"], result["half_baseline"])
        third = np.concatenate(
            [historical["third"][f]["columns"][1] for f in ("0", "-1")]
        )
        np.testing.assert_allclose(hidden @ third, row["sign24"], atol=1e-12)


def test_held_axis_and_false_gains(receipt):
    rows = receipt["rows"]
    for i, name in enumerate(("twinA", "twinB")):
        rho = sum(t.launch(t.h.r.ALT, (0.6, -0.6)[i]))
        np.testing.assert_allclose(
            2 * rho - t.h.r.pure(t.h.r.S), t.h.r.ARMS[name], atol=1e-13
        )
    np.testing.assert_allclose(
        receipt["twin_sign24_prediction"], rows["twin"]["sign24"], atol=1e-13
    )
    assert 0.942 < receipt["normalized_determinant"] < 0.943
    for name, row in rows.items():
        f = row["forecasts"]
        predicted = 3 / sqrt(8) if name == "shift" else 1.25
        for gain in ("trace", "launch02", "write5"):
            assert f[gain]["score"] == pytest.approx(predicted)
        assert f["uniform_clocks"]["score"] == pytest.approx(1)
        if name != "shift":
            np.testing.assert_allclose(f["trace"]["relative"], 0.8)
            assert f["cubic"]["score"] == pytest.approx(predicted)
    assert rows["shift"]["forecasts"]["cubic"]["score"] > 1.10385
    np.testing.assert_allclose(rows["z"]["forecasts"]["launch02"]["relative"], [0.5, 2])


def test_error_budgets():
    err = 1e-7
    coordinate = 2 * 254 * 15 * err / (1 - 14 * err * 254)
    assert (1 + sqrt(3)) * coordinate < 0.0021
    assert 0.5 * log((0.8 + 0.0021) / (0.2 - 0.0021)) - log(2) < 0.0067
    assert log(2) - 0.5 * log((0.8 - 0.0021) / (0.2 + 0.0021)) < 0.0067
    assert 1.25 * 0.95 / 1.05 > 1.05 / 0.95
    assert 1.10385 * 0.991 / 1.009 > (3 / sqrt(8)) * 1.009 / 0.991
