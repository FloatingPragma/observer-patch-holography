"""Independent charge, finite-drive and susceptibility checks."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous import (
    response as a,
)

DATA = json.loads((a.HERE / "readings.json").read_text())


def test_actual_parities():
    # Both contacts have charge-four writes on all three sectors. The two
    # parities read on the same copy commute, including their electric shifts.
    words, _ = a.measure.price.component()
    k = a.measure.band.k
    lookup = {w: j for j, w in enumerate(words)}
    labels = np.array([a.measure.band.label(w) for w in words])
    uniform = np.eye(3)[labels] / np.sqrt(30)
    for n, edges in enumerate([[(2, 3)], [(0, 1)], [(0, 1), (2, 3)]]):
        target = np.zeros((90, 90))
        for i, w in enumerate(words):
            x = list(w)
            total = 0
            for s, t in edges:
                gate = k.swap_term(x[s], x[t])
                x[s], x[t] = gate.left, gate.right
                assert abs(gate.flux) == 4
                total += gate.flux
            if tuple(x) in lookup:
                j = lookup[tuple(x)]
                target[i, j] = 1
                assert abs(total) == 4 * (a.PAIRS[n][1] - a.PAIRS[n][0])
        result = uniform.T @ target @ uniform
        expected = np.zeros((3, 3))
        u, v = a.PAIRS[n]
        expected[u, v] = expected[v, u] = 1
        np.testing.assert_allclose(result, expected, atol=1e-14)


def test_complex_stationary_current():
    # Keep both explicit contact derivative and state induced by a harmonic
    # perturbation. Solve the Liouville equation independently in sector basis.
    H = np.array(DATA["spectrum"]["projected"])
    _, V = np.linalg.eigh(H)
    q = np.diag([-1, 0, 1])

    def comm(a, b):
        return a @ b - b @ a

    ground = np.outer(V[:, 0], V[:, 0])
    rho = -comm(q, comm(q, ground))
    projected = V @ np.diag(np.diag(V.T @ rho @ V)) @ V.T
    hp = 1j * comm(q, H)
    j = 1j * comm(H, q)
    jp = 1j * comm(hp, q)
    explicit = np.trace(jp @ projected)
    assert abs(explicit) > 0.1
    generator = np.kron(H, np.eye(3)) - np.kron(np.eye(3), H.T)
    for nu in (0.0, 0.05, 0.1, 0.2):
        z = 1e-5 - 1j * nu
        r = np.linalg.solve(
            z * np.eye(9) + 1j * generator, -1j * comm(hp, projected).ravel()
        ).reshape(3, 3)
        current = explicit + np.trace(j @ r)
        if nu == 0:
            assert abs(current) < 2e-10
        else:
            np.testing.assert_allclose(
                current, -(z**2) * a.derived(1j * z)[0][0], atol=2e-12
            )
            df = (a.derived(nu + 1e-6)[0][0] - a.derived(nu - 1e-6)[0][0]) / 2e-6
            np.testing.assert_allclose(
                a.derived(nu)[0][1], a.derived(nu)[0][0] + nu * df, rtol=2e-9
            )


def test_stationary_limits_and_controls():
    assert 0 < a.F < 1
    assert len(DATA["spectrum"]["lines"]) == 4
    for row in DATA["spectrum"]["lines"]:
        assert min(row["carrier_group"]) > 0
        assert max(row["dimer"]) < 0
        assert min(row["gibbs_10"]) > 0 and row["gibbs_1"][0] < 0
        assert (row["gibbs_1"][1] > 0) == (row["frequency"] == 0.2)
        np.testing.assert_allclose(
            row["carrier_group"], a.derived(row["frequency"])[0], rtol=1e-11
        )
    assert len(DATA["coherences"]) == 10
    for r in DATA["coherences"]:
        R = np.linalg.norm(r["pos"] @ a.g.B)
        predicted = -a.ETA * np.array([1, 1, 4]) / (2 * R)
        actual = np.mean(r["change"], axis=0)
        np.testing.assert_allclose(actual / predicted, r["ratio"], atol=1e-13)
        assert max(abs(actual / predicted - 1)) < 0.0018
        # Evaluate directional strength at fixed distance and two wave normals.
        for n in np.eye(2):
            N = r["pos"] @ a.g.B / R
            moment = np.mean((a.AXES @ N) ** 2 * (a.AXES @ n) ** 2)
            np.testing.assert_allclose(8 * moment, 1 + 2 * (n @ N) ** 2)


def test_dimer_control():
    # The very same static cancellation holds on a dimer. Reversing the
    # sign requires an inversion on that two-level subsystem.
    H = np.array([[1, -a.F], [-a.F, 1]]) / 2
    d, q, ground, derivative = a.stationary(H, np.array([-0.5, 0.5]), 0)
    assert abs(derivative.trace()) < 1e-14
    for nu in (0.1, 0.2):
        np.testing.assert_allclose(
            a.dispersion(d, q, derivative, nu), a.derived(nu)[1], atol=1e-14
        )
