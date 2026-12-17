"""Cross-check the direct inequality, hidden return and the scope of the test."""

import json
from itertools import combinations

import numpy as np
import pytest

from . import rail_growth as g
from .rail_transfer import unpack


def test_replay():
    assert g.make() == json.loads((g.HERE / "rail_growth.json").read_bytes())


@pytest.mark.parametrize("name", ["P", "Q"])
def test_both_certificates(name):
    # Independent checks via numpy eigensolve and signed first interventions.
    rows = g.read("rail_motion")["panels"][name]
    P = np.array(rows["probabilities"])[1:]
    raw = g.read("rail_interference")
    z = raw["panels"][name]
    cal = np.array(z["calibration"]) / raw["unit"]
    p = (np.array(z["unmarked"]) / raw["unit"]) @ np.linalg.inv(cal)
    flip = np.array(z["single_reversal"]) / raw["unit"]
    v = (flip[:, 0] + 1j * flip[:, 1]) @ np.linalg.inv(cal)
    W = (p[1] - v) / 2
    X = np.vstack([p[1] - W.sum(0), W]).T
    A = (12 + 5j) * X / 13
    D = np.diag((p[0] + p[1]) / 2)
    B = (A + A.conj().T) / 2 - 0.105 * D + 300 * P.T @ P
    assert np.linalg.eigvalsh(B)[0] > 0.00217
    u = unpack(g.read("rail_transfer")["panels"][name]["operator"])

    def V(i):
        T = np.linalg.matrix_power(u, i)
        return T.conj().T * T[:, 0]

    np.testing.assert_allclose(V(8).conj().T @ V(7), X, atol=2e-7, rtol=0)
    Y = V(2).conj().T @ V(1)
    assert np.linalg.eigvalsh(0.5j * (Y - Y.conj().T) + 200 * P.T @ P)[0] > 0.02971
    # The measured near cancellation profile retains a strong 7 to 8 signal.
    f = np.linalg.svd(P)[2][-1]
    assert np.linalg.norm(P @ f) < 1e-14
    assert abs(f @ X @ f) / np.sqrt((p[0] @ (f * f)) * (p[1] @ (f * f))) > 0.146


def test_increasing_ratio():
    for vals in g.CASES.values():
        r, c, det = map(float, vals)

        def upper(r, c, det=det):
            t = r ** np.arange(11)
            t = t / (1 + c * t)
            return np.array(
                [
                    det * ((t[9] - t[10]) / (t[i] - t[j])) ** 2
                    for i, j in combinations(range(11), 2)
                ]
            )

        assert np.all(upper(r * 0.92, c * 0.8) <= upper(r, c) + 1e-12)


def test_optical_positive_control():
    # A normalized finite Gram family CAN carry the proposed dates.
    # This control supplies them and does not use the G aperture.
    r = 0.562
    t = r ** np.arange(11)
    K = np.eye(11)
    for i, j in combinations(range(11), 2):
        K[i, j] = K[j, i] = -0.25 * ((t[9] - t[10]) / (t[i] - t[j])) ** 2
    assert np.linalg.eigvalsh(K)[0] > 0.6
    assert np.sqrt(K[0, 9] / K[0, 3]) == pytest.approx(1 / (1 + r**3 + r**6))
    assert np.linalg.norm(K[0, 1:]) < 0.000041
    assert abs(K[7, 8]) < 0.101


def test_zero_contrast_defeats_certificate():
    with pytest.raises(ValueError):
        g.certify([[0.0] * 11] * 10, [[[0.0, 0.0]] * 11] * 11)
