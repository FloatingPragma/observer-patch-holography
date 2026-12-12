"""Independent full cone graph and continuum angular kernel checks."""

from math import pi
import json

import numpy as np
from pytest import approx
from scipy.special import roots_legendre

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.cone import (
    lattice,
    measure,
)


def test_blocks():
    # Construct every vertex by cyclic index on its hexagonal ring.
    # No rotational character enters this reference spectrum.
    L = 7
    for m in (5, 6):

        def i(r, j):
            return 1 + m * r * (r - 1) // 2 + j % (m * r)

        B = np.zeros((i(L, 0), i(L, 0)))
        for h in range(m):
            B[0, i(1, h)] = 1
            for r in range(1, L):
                for j in range(r):
                    u = i(r, r * h + j)
                    B[u, i(r, r * h + j + 1)] = 1
                    if r < L - 1:
                        for a in range(-int(j == 0), 2):
                            B[u, i(r + 1, (r + 1) * h + j + a)] = 1
        B += B.T
        assert np.all(B.sum(axis=1)[1 : i(L - 1, 0)] == 6)
        A = np.ones(len(B))
        A[0] = m / 6
        stiffness = 6 * np.eye(len(B)) - B / np.sqrt(A[:, None] * A)
        lam, U = np.linalg.eigh(stiffness)
        parts = np.sort(
            np.concatenate(
                [
                    np.linalg.eigvalsh(lattice.sector_matrix(m, L, j)[0])
                    for j in range(m)
                ]
            )
        )
        assert np.max(abs(lam - parts)) < 1e-12
        # Outer products of one specified central hexagon's six edges.
        H = U / np.sqrt(A[:, None])
        F = H[i(2, 1)] - H[[i(2, 2), i(3, 2), i(3, 1), i(2, 0), i(1, 0), i(1, 1)]]
        actual = (np.array([F, F + np.roll(F, -1, axis=0)]) ** 2) @ (
            lam ** (-1.5) / np.sqrt(1 - lam / 36)
        )
        result = lattice.costs(m, L, np.array([[1, 1]]))[0]
        assert np.max(abs(actual - result)) < 1e-12


def test_continuum_angular_kernel():
    # Exact impact of the six differences under the smooth cone image
    # before taking any derivatives or large-radius expansion.
    R = 120.0
    x = np.vstack((np.zeros(2), lattice.BEARINGS)) + [0, R]
    r = np.linalg.norm(x, axis=1)
    phi = np.arctan2(x[:, 1], x[:, 0])
    p = 6 / 5
    z, w = roots_legendre(240)
    t = (z + 1) * 40
    kernel = np.zeros((len(x), len(x)))
    for tau, wt in zip(t, w, strict=True):
        dirs = p * (pi + phi[:, None] - phi[None, :])
        angular = -p * np.sin(dirs) / (np.cosh(p * tau) - np.cos(dirs)) / (2 * pi)
        hyp = np.sqrt(r**2 + r[:, None] ** 2 + 2 * r * r[:, None] * np.cosh(tau))
        kernel -= measure.G * 40 * wt * (angular + angular.T) * hyp
    P = np.eye(7)[0] - np.eye(7)[1:]
    D = P + np.roll(P, -1, axis=0)
    a, b = measure.images(576)[0][[0, 3]]
    one = a + np.diag(P @ kernel @ P.T)
    two = b + np.diag(D @ kernel @ D.T)
    tags = lattice.compare(one, two, np.array([0.0, R]))
    for q, reference in measure.limits()["coefficient"].items():
        assert tags[q]["scaled_inward"] == approx(reference["inward"], rel=0.0001)
        assert abs(tags[q]["transverse"]) < 1e-13


def test_spheres():
    receipt = json.loads((measure.HERE / "measurements.json").read_text())
    assert [len(g["readings"]) for g in receipt["spheres"]] == [6, 32]
    for row in receipt["spheres"][1]["readings"]:
        values = row["tags"]
        assert (
            values["-3"]["inward"] > values["1"]["inward"] > values["0"]["inward"] == 0
        )
        assert values["0"]["mobility"] == approx(1 / 6)
    for record in receipt["spheres"][1]["traces"]:
        control = record["readings"]["0"]
        assert abs(control["inward"]) <= record["shift_truncation"]
        if record["face"] == 4:
            assert control["graph_inward"] < -2e-5
        for q in ("1", "-3"):
            data = record["readings"][q]
            assert sum(data["probabilities"].values()) == approx(1.0)
            assert data["inward"] > 20 * record["shift_truncation"]
            assert data["acceleration"] == approx(data["initial"], rel=0.0002)
            assert data["graph_inward"] > control["graph_inward"]
            if record["face"] == 4:
                assert data["graph_inward"] < 0
            else:
                assert abs(data["graph_inward"] - data["inward"]) < 1e-12
