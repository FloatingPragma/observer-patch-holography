"""Check the energy against a direct disc matrix and a separate covariance square root."""

import json

import numpy as np
from scipy.linalg import sqrtm

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.energy.measure import (
    HERE,
    Survey,
    flat,
    moments,
    wall_energy,
)

DATA = json.loads((HERE / "energy.json").read_text())


def test_complete_wedges_without_characters():
    wall = 6
    for p in (4, 5, 6):
        index = {
            (j, u, n - u): 1 + j * wall * (wall - 1) // 2 + n * (n - 1) // 2 + u - 1
            for j in range(p)
            for n in range(1, wall)
            for u in range(1, n + 1)
        }

        def slot(j, u, v):
            if u + v == 0:
                return 0
            return index[j, u, v] if u else index[(j + 1) % p, v, 0]

        mat = 6 * np.eye(len(index) + 1)
        for j in range(p):
            for u in range(wall):
                for v in range(wall - u):
                    for du, dv in ((1, 0), (0, 1), (1, -1)):
                        if (u == du == 0) or v + dv < 0 or u + v + du + dv >= wall:
                            continue
                        a, b = slot(j, u, v), slot(j, u + du, v + dv)
                        mat[a, b] = mat[b, a] = (
                            -np.sqrt(6 / p) if min(a, b) == 0 else -1
                        )
        assert np.count_nonzero(mat[0, 1:]) == p
        expected = np.trace(sqrtm(mat - mat @ mat / 36)) / 2
        assert abs(wall_energy(p, wall) - expected) < 1e-9


def test_local_quadratures_with_independent_covariance():
    chart = Survey(2).full
    a, sites, energy = moments(chart)
    C = np.zeros((len(chart.seams), len(a)))
    for i, row in enumerate(chart.sides):
        for j, sign in row:
            C[i, j] = sign / np.sqrt(a[j])
    M = C.T @ C
    t = np.sqrt(a / a.sum())
    zero = np.outer(t, t)
    W = sqrtm(M - M @ M / 36 + zero)
    X = (np.linalg.inv(W) - zero) / 2
    centered = (W - zero) / 2
    J = M @ X @ M
    phi = centered + J / 36
    np.testing.assert_allclose(
        sites, np.column_stack([phi.diagonal(), J.diagonal()]), atol=1e-10
    )
    # In the original c5 form this also needs an electric variance on every seam.
    electric = np.trace(C @ X @ C.T)
    assert abs((electric + np.trace(phi - J / 18)) / 2 - energy) < 1e-9


def test_flat_reference_and_receiver_counts():
    value, err = flat(1024, 1024)
    assert value < DATA["reference"] < value + err
    assert 0 < DATA["reference_upper_error"] < 1.3e-7
    for row in DATA["spheres"]:
        for d, record in [
            (12, row["per_tip"]),
            *((1, r) for r in row["through_shell"]),
        ]:
            estimate = (
                record["flux_second"]
                - record["curl_second"] / 36
                - record["area"] * DATA["reference"]
            ) / d
            low, high = record["local_interval"]
            assert 0.15 < low < estimate < high < 0.18
            assert low < record["excess"] < high
        assert 0.15 < row["finite_torus_per_tip"] < 0.18


def test_no_positive_proportional_transfer_on_control():
    for row in DATA["cones"]:
        a, b, c = row["energies"]
        x, y = row["excesses"]
        assert abs(a - 4 * c / 6 - x) < 1e-5 and abs(b - 5 * c / 6 - y) < 1e-5
        assert y < x < 2 * y
    for data in DATA["cones"][0]["material"].values():
        a, b, c = data["radial_coefficients"]
        assert a - c > 2 * (b - c) > 0
