"""Independent sign, launch, readout and curvature checks on the same six holders."""

import json
import numpy as np
import pytest

from . import cut_correlation as c


@pytest.fixture(scope="module")
def receipt():
    return c.collect()


def test_launch_isospectral():
    q = c.rr.Q
    for z in [c.U, -c.U, c.U.conjugate(), np.exp(0.123j)]:
        rotation = np.diag([1, 1, z.conjugate()])
        assert np.allclose(c.arms(z), rotation @ c.arms(1) @ rotation.conj().T)
        pair = 2 * c.arms(z)
        assert np.allclose(np.linalg.eigvalsh(pair), [0, 1 / 3, 2 / 3])
        assert np.allclose(pair.sum(0), 2 * np.eye(3) / 3)
        assert np.allclose(pair[:, :2, :2], np.eye(2) / 3)
        k = q.T @ c.skew(z) @ q
        assert np.allclose(k, np.sqrt(2 / 3) * np.array([[0, z], [z.conjugate(), 0]]))
    with pytest.raises(ValueError):
        c.arms(1.1j)


def test_no_field_labels_needed(receipt):
    b = receipt["pilots_minus_shuffled"]
    rows = receipt["trials"]
    assert np.linalg.norm(b[0]) < 1e-12
    assert np.linalg.det(b[1:3]) > 6.6e-7
    assert np.linalg.norm(receipt["weight_banks"]["4_6"], 1) < 0.692
    assert np.linalg.norm(receipt["weight_banks"]["18_20"], 1) < 0.043
    for name, row in rows.items():
        delta = row["clicks"] - rows["shuffled"]["clicks"]
        assert abs(row["shifts"]["D"]) < 1e-12
        assert abs(row["shifts"]["delayed"] - row["predicted_shift"]) < 4e-9
        assert abs(row["shifts"]["P"] - row["predicted_shift"]) < 1e-12
        assert abs(np.sum(row["contact_shifts"]) - row["shifts"]["P"]) < 1e-12
        assert (
            abs(row["predicted_shift"] - receipt["weight_banks"]["18_20"] @ delta[3:])
            < 1e-12
        )
        assert abs(complex(*row["recovered"]) - c.ARMS[name]) < 1e-10
    assert rows["up"]["shifts"]["P"] > 0.00044
    assert rows["down"]["shifts"]["P"] < -0.00044
    assert np.max(abs(rows["null"]["contact_shifts"])) < 1e-12
    assert np.max(abs(rows["null"]["clicks"] - rows["shuffled"]["clicks"])) > 0.004
    assert np.all(np.sign(rows["up"]["contact_shifts"]) == [1, 1, -1, -1, -1])


def test_receipt_and_calibration(receipt):
    # Verify all saved numbers. The independent sharp calibration was recorded
    # before these coherent conditional probes were chosen.
    def match(actual, expected):
        if isinstance(actual, dict):
            assert actual.keys() == expected.keys()
            for key in actual:
                match(actual[key], expected[key])
        elif isinstance(actual, str) or actual is None:
            assert actual == expected
        else:
            np.testing.assert_allclose(actual, expected, atol=2e-11, rtol=0)

    match(receipt, json.loads(c.OUT.read_bytes()))
    panel = json.loads(c.md.OUT.read_bytes())["fields"]
    costs = np.stack([panel[f]["response"]["P"]["real"] for f in ("0", "-1")])
    assert abs(c.trace_price(costs) - receipt["price_coefficient"]) < 1e-10


def test_same_launch_two_extensions(receipt):
    panel = json.loads(c.md.OUT.read_bytes())["fields"]
    raw = [panel[f]["response"]["P"] for f in ("0", "-1")]
    prices = np.array([np.array(a["real"]) + 1j * np.array(a["imag"]) for a in raw])
    held = receipt["held_weight_change"]
    assert held["scaled"]["click_18"] - held["fixed"]["click_18"] > 0.00043
    assert held["scaled"]["price"] - held["fixed"]["price"] > 0.000013
    expected = receipt["conditional_curvature_times_length_squared"]
    step = 0.04
    for scale, key in enumerate(("fixed_covariance", "proportional_to_m")):
        slopes = []
        for axis in c.rr.PAULI:
            means = []
            for t in (-step, 0, step):
                change = t * axis / 2
                z = c.U / 2 * (1 + scale * np.trace(change).real / c.ORIGIN)
                pair = c.arms(z, change)
                assert np.min(np.linalg.eigvalsh(pair)) > 0
                assert np.allclose(
                    c.rr.Q.T @ pair.sum(0) @ c.rr.Q, np.eye(2) / 3 + change
                )
                means.append(c.measure(prices, pair))
            assert abs(means[1] - expected["gain"]) < 1e-10
            slopes.append((means[-1] - means[0]) / (2 * step))
        assert (
            abs(slopes[0] ** 2 - np.dot(slopes[1:], slopes[1:]) - expected[key]) < 1e-10
        )
    assert expected["proportional_to_m"] - expected["fixed_covariance"] > 0.00022
