"""Independent number-basis expansion for the source forecast."""

from itertools import combinations_with_replacement
import json
from math import factorial, prod
import unittest

import numpy as np

from . import predict

LIMIT = 7


def finite(d, A, L, marked):
    # Orthonormalize the collector rows, then find the three remaining
    # directions needed to contain the displacement columns.
    U = np.linalg.qr(A.conj().T)[0]
    V = np.linalg.qr(d - U @ (U.conj().T @ d))[0]
    B = np.column_stack((U, V))
    np.testing.assert_allclose(B.conj().T @ B, np.eye(5), atol=2e-14)
    x = B.conj().T @ d
    np.testing.assert_allclose(B @ x, d, atol=2e-14)
    zero = np.exp(-np.sum(abs(x) ** 2, axis=0) / 2)
    tags = np.eye(3) if marked else np.ones((3, 1))
    # Each number vector appears once. A mark keeps alternatives orthogonal.
    by_word = {}
    for n in range(LIMIT + 1):
        for occ in combinations_with_replacement(range(5), n):
            denom = prod(factorial(m) for m in np.bincount(occ))
            coeff = zero * np.prod(x[list(occ)], axis=0) / np.sqrt(denom)
            by_word[occ] = tags.T @ (coeff[:, None] * L)

    def norm(v):
        return np.vdot(v, v).real

    total = sum(map(norm, by_word.values()))
    empty = sum(norm(v) for k, v in by_word.items() if not k or k[0] >= 2)
    spectators = [k for k in by_word if (not k or k[0] >= 2) and len(k) < LIMIT]
    one = np.array([[by_word[(r,) + k] for k in spectators] for r in (0, 1)])
    output = np.einsum("ij,jkar->ikar", (A @ U) / np.sqrt(predict.CAP), one)
    # Test the three Pauli products on the success ensemble.
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    states = output.transpose(1, 2, 0, 3).reshape(-1, 4)

    def pair(op):
        return np.vdot(states, states @ np.kron(op, op).T).real / norm(states)

    bell = (1 + pair(X) - pair(Y) + pair(Z)) / 4
    return dict(
        release=total * 3 / 128,
        nonempty=1 - empty / total,
        one=norm(one) / total,
        success=norm(output) / total,
        bell=bell,
        vacuum_only=norm(output[:, 0]) / total,
    )


class Forecast(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, cls.chart, cls.d, cls.angle, cls.A = predict.inputs()
        cls.data = json.loads(predict.OUT.read_text())

    def test_number_sum(self):
        radius = np.max(np.linalg.norm(self.d, axis=0) ** 2)
        self.assertLess(radius, 0.02)
        q = predict.source.Q
        for tag, row in self.data["results"].items():
            L = np.exp(-1j * self.angle[:, None]) * q if tag == "uncompensated" else q
            direct = finite(self.d, self.A, L, tag == "marked")
            self.assertAlmostEqual(
                direct["release"], row["release_per_triple"], delta=1e-12
            )
            for obs, field in [
                ("one", "one"),
                ("nonempty", "nonempty"),
                ("success", "filter_success"),
            ]:
                self.assertAlmostEqual(
                    direct[obs], row["given_release"][field], delta=1e-12
                )
                self.assertAlmostEqual(
                    direct[obs] * direct["release"],
                    row["per_prepared_triple"][field],
                    delta=1e-12,
                )
            self.assertAlmostEqual(
                direct["bell"], row["bell_given_filter_success"], delta=1e-12
            )
            self.assertGreater(direct["success"] - direct["vacuum_only"], 1e-6)
            self.assertEqual(direct["bell"] < 0.5, tag == "marked")

    def test_propagate_both(self):
        rotation = np.exp(150j * np.angle(self.chart.phase))
        L = predict.source.Q
        free = predict.forecast(self.d * rotation[:, None], self.A * rotation.conj(), L)
        self.assertEqual(free, self.data["results"]["compensated"])
        parked = predict.forecast(self.d * rotation[:, None], self.A, L)
        self.assertLess(parked["given_release"]["one"], 0.1)
