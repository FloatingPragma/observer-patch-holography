"""Independent angular integration, sign controls and hidden-launch mixing."""

import json
import numpy as np
from scipy.integrate import quad

from . import cut_mixture as q


def test_pilots_and_gains():
    fresh = q.report()
    saved = json.loads(q.OUT.read_bytes())
    saved["twinA_weight"] = tuple(saved["twinA_weight"])
    assert fresh == saved
    for panel in fresh["gain"].values():
        assert panel["twinA"] == panel["twinB"]
        assert panel["twinA"] * panel["diluted"] * (225 / 19 - 9 / 4) > 0.35


def test_cut_at_all_angles_and_two_quadratures():
    for label, g in (("centre", 1), ("diluted", 1), ("diluted", 0)):
        y = q.r.coordinates(q.r.Q.T @ q.r.ARMS[label] @ q.r.Q)
        for lam in q.LAM:
            k = q.r.Q.T @ q.mix(lam) @ q.r.Q
            x = q.r.coordinates(k)
            for n in (
                [1, 0, 0],
                [0, 1, 0],
                [0, 0, 1],
                q.r.coordinates(q.r.ALT)[1:] / 2,
            ):
                effect = np.eye(2) - np.einsum("j,jab->ab", n, q.r.PAULI[1:])
                assert abs(q.cut(x, n) - np.trace(k @ effect)) < 1e-12
                assert q.cut(x, n) > 0.399
            d = np.linalg.norm(x[1:] - y[1:])
            tau = x[0] - y[0]
            if not g:
                assert tau - d > 0.066
            value = q.kernel(x, y, g)
            for part in (np.real, np.imag):
                direct = (
                    quad(
                        lambda t: part((g + 1j * (tau - d * t)) ** -2),
                        -1,
                        1,
                        epsabs=1e-12,
                        epsrel=1e-12,
                    )[0]
                    / 2
                )
                assert abs(direct - part(value)) < 1e-10
        assert q.controls(label, g)["midpoint_gap"] > 0.15


def test_private_coin_is_fresh_on_each_copy():
    a, b = q.r.ARMS["twinA"], q.r.ARMS["twinB"]
    joint = np.kron(a, a)
    shared = (joint + np.kron(b, b)) / 2
    pooled = q.mix(0.5)
    fresh = np.kron(pooled, pooled)
    swap = np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    for matrix, expected in ((fresh, 0.5), (shared, 0.68)):
        assert abs(np.trace(swap @ matrix) - expected) < 1.0e-12
        for axis in (0, 1):
            assert (
                abs(
                    np.trace(matrix.reshape(3, 3, 3, 3), axis1=axis, axis2=axis + 2)
                    - pooled
                ).max()
                < 1.0e-12
            )
    assert abs(q.n.collision(a, b)[0, 3] - 0.32) < 1.0e-12
