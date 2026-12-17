"""Independent matrix, decision-tree and label entropy checks."""

import json
from functools import cache
from math import log

import numpy as np

from . import quantum as q

V, W = q.aperture.NODES, q.aperture.WEIGHTS
Z = np.sum(V**2, axis=1)
RECORD = json.loads((q.HERE / "quantum.json").read_text())


def test_receipt():
    q.experiment.replay(q.run(), RECORD)
    for name in RECORD["rules"]["gates"]:
        for key, row in RECORD[name].items():
            hist = np.array(row["public"])
            assert (hist.sum(axis=1) == row["offers"]).all()
            assert hist[0, 3] == hist[1, 3]
            assert abs(row["estimate"] - row["predicted"]) < row["width"]
            assert (abs(row["estimate"]) < row["width"]) == (key == "shuffle")


def test_dual_matrices_and_spin():
    for m, price, code in [(3, 0, "3"), (4, 0, "4"), (5, 1 / 16, "5_minus_1_over_16")]:
        signed = np.zeros((2**m, 2**m), complex)
        for (x, y, z), wt in zip(V, W * (1 / 6 - Z / 3 - price), strict=True):
            rho = np.array([[1 + z, x - 1j * y], [x + 1j * y, 1 - z]]) / 2
            whole = np.eye(1)
            for _ in range(m):
                whole = np.kron(whole, rho)
            signed += wt * whole
        spec = RECORD["rules"]["spectra"][code]
        expected = sorted(float(q.F(k)) for k, n in spec.items() for _ in range(n))
        np.testing.assert_allclose(
            np.linalg.eigvalsh(signed), expected, rtol=0, atol=2e-16
        )

    # J² from the actual swaps. On six qubits J² = sum(Pij) - 3 I.
    j2 = -3 * np.eye(64)
    for i in range(6):
        for k in range(i):
            perm = np.arange(64).reshape((2,) * 6).swapaxes(i, k).ravel()
            j2 += np.eye(64)[perm]
    vals, vecs = np.linalg.eigh(j2)
    targets = RECORD["rules"]["spin01"]
    weights = np.select([abs(vals) < 1e-10, abs(vals - 2) < 1e-10], targets)
    diagonal = (vecs * vecs) @ weights
    for z, expected in zip(q.Z, RECORD["rules"]["gates"]["moments_6"], strict=True):
        p = (1 + np.sqrt(float(z))) / 2
        rho = np.ones(1)
        for _ in range(6):
            rho = np.kron(rho, [p, 1 - p])
        assert abs(rho @ diagonal - expected) < 1e-10


def test_sharp_optimum():
    # Back up only the scalar terminal rewards with unscaled Born factors.
    for m in (8, 9):

        @cache
        def optimum(state, limit=m):
            if sum(state) == limit:
                likelihood = np.prod(
                    ((1 + V) / 2) ** state[:3] * ((1 - V) / 2) ** state[3:], axis=1
                )
                return max(0, (W * (1 / 6 - Z / 3)) @ likelihood)

            def branch(i):
                return optimum(state[:i] + (state[i] + 1,) + state[i + 1 :])

            return max(branch(i) + branch(i + 3) for i in range(3))

        gain = optimum((0,) * 6)
        assert (
            abs(gain - float(q.F(RECORD["rules"]["optimal_gain"]["sharp" + str(m)])))
            < 1e-13
        )
        assert (gain > q.panel.AREA) == (m == 9)


def test_blind_disclosure_entropy():
    b = np.array([0.4, -0.7, 0.9])
    for name, gate in RECORD["rules"]["gates"].items():
        weights = W * np.asarray(gate)[q.GROUP]
        visible = sum(weights)
        matrix = visible * np.eye(3) / 6 - (V.T * weights) @ V
        np.testing.assert_allclose(matrix, q.panel.AREA * np.eye(3), rtol=0, atol=1e-10)
        shift = weights @ (b @ b / 6 - (V @ b) ** 2) / 8

        def entropy(change, prob=visible):
            p = prob / 2 + change
            law = np.array([p / 2, p / 2, prob - p, 1 - prob])
            return -law @ np.log(law)

        diff = entropy(shift) - entropy(-shift)
        assert abs(4 * diff / log(2) - q.panel.AREA * (b @ b)) < 1e-10
        assert (
            abs(visible - q.aperture.moments(0.75)[0]) < 1e-10
            if name == "moments_6"
            else visible > 0.25
        )
