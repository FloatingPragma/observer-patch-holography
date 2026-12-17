"""Independent dynamics, a basis test, the mask minimum and adverse readings."""

import json
from itertools import combinations

import numpy as np
import pytest

from . import rail_transfer as t
from .test_motion import same, saved
from .test_rail_motion import alternate


def test_receipt():
    same(json.loads(json.dumps(t.make())), saved("rail_transfer"))


def test_three_screens_without_prior_gate_or_held_records():
    raw = saved("rail_interference")
    U = alternate()
    x = t.predict(U, 7)
    phases = x / abs(x)
    B = phases.conj()[:, None] * U * phases
    B *= np.conj(B[0, 0]) / abs(B[0, 0])
    for name, y in raw["panels"].items():
        # The phase and all independent calibration records are absent here.
        del y["withheld"]
        C, v, report = t.decode(raw, name)
        assert np.linalg.norm(v - B, ord=2) < report["operator_error"] < 1e-4
        # Electromagnetic readout masks alone recover all eleven projectors.
        np.testing.assert_allclose(C @ np.linalg.inv(C), np.eye(11), atol=1e-11)
        assert report["algebra"]["minimum_amplitude"] > 0.35
        G = t.clock(v, report["operator_error"])
        assert G["chosen"] == [1, 8]
        values, P = np.linalg.eig(U)
        weights = abs(P[0]) ** 2
        i, j = np.argsort(-weights)[[0, 7]]
        delta = np.angle(values[j] / values[i]) / np.log(weights[i] / weights[j])
        assert G["step"][0] < delta < G["step"][1]


def test_no_two_site_reversal_resolves_the_linear_problem():
    U = alternate()
    a = t.predict(U, 8)
    c = U @ a
    # Compute the residual directly in the gate frame. Unit phases at
    # the three displayed dates do not change the ranks.
    passed = set()
    for k in range(4):
        for sites in combinations(range(11), k):
            s = np.ones(11)
            s[list(sites)] = -1
            h = (U @ (s * a)) / c
            if np.linalg.matrix_rank(U * s - h[:, None] * U, tol=1e-8) == 10:
                passed.add(sites)
    assert passed == {
        tuple(sorted([x, y, z])) for x in (1, 7) for y in (2, 3) for z in (4, 9)
    }


def test_uninformative_or_reversed_response():
    raw = saved("rail_interference")
    row = raw["panels"]["P"]
    C, U, d = t.decode(raw, "P")
    row["withheld"][1] = [-x for x in row["withheld"][1]]
    with pytest.raises(ValueError, match="held phase"):
        t.phase_test(U, C, row, raw["unit"], d["operator_error"])
    row["triple_reversal"] = [row["unmarked"][2], [0] * 11]
    raw["second_sites"] = []
    with pytest.raises(ValueError, match="phase calibration"):
        t.decode(raw, "P")
    row["calibration"][1] = row["calibration"][0]
    with pytest.raises(np.linalg.LinAlgError):
        t.decode(raw, "P")


def test_an_untested_sequence_of_diagonal_operations():
    # Compare a longer conditional history with the direct gates, including
    # a destructive projection, a phase and a partial attenuation.
    U = alternate()
    for row in saved("rail_transfer")["panels"].values():
        v = t.unpack(row["operator"])

        def apply(T):
            a = np.eye(11)[:, 0] + 0j
            a = T @ T @ T @ T @ a
            a[[1, 2, 4]] = 0
            a = np.linalg.matrix_power(T, 5) @ a
            a[7] *= 1j
            a[8] *= 0.5
            return abs(T @ T @ a) ** 2

        assert abs(apply(U) - apply(v)).sum() < 22 * row["operator_error"]
