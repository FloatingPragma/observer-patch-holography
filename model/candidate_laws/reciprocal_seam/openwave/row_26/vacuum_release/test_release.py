"""Checks independent of the simplified four-position reduction."""

from itertools import product
import json
import math

import networkx as nx
import numpy as np
from pytest import approx
from scipy import sparse

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release import (
    boundary,
    sphere,
)


def test_reflection():
    # Compare the doubled periodic vertical Fourier sum directly to the
    # finite tridiagonal having zero field on both exterior rows.
    L = 10
    depths = np.arange(1, L)
    v = np.pi * np.arange(2 * L) / L
    for u in (0, 0.44, 1.89, np.pi):
        eye = np.eye(L - 1)
        C = 6 - 2 * np.cos(u)
        T = -2 * np.cos(u / 2)
        eig, basis = np.linalg.eigh(
            C * eye + T * (eye[1:].T @ eye[:-1] + eye[:-1].T @ eye[1:])
        )
        covariance = (basis / (eig**1.5 * np.sqrt(1 - eig / 36))) @ basis.T
        # Uniform mode kills every odd test.
        vals = C + 2 * T * np.cos(v)
        vals[vals == 0] = np.inf
        even = vals < np.inf
        kernel = np.zeros_like(vals)
        kernel[even] = vals[even] ** (-1.5) / np.sqrt(1 - vals[even] / 36)
        profile = np.fft.ifft(kernel).real
        compared = profile[depths[:, None] - depths] - profile[depths[:, None] + depths]
        assert np.max(np.abs(covariance - compared)) < 1e-12


def test_gauss_dressings():
    # Directly balance a lower with three remote colours or one colour
    # with two remote colours and a lower. Check that paths with different
    # starting sites arriving at the same site differ only by the
    # curl-space projection used in the interference calculation.
    for level, remote in [(3, (895, 893, 892)), (4, (3583, 3582, 3579))]:
        s = sphere.Survey(level)
        probes = [s.packet(i) for i in range(3, s.k - 1)]
        ds = nx.multi_source_dijkstra_path_length(
            nx.Graph(s.full.seams), [u for path in probes for u in path]
        )
        assert min(ds[v] for v in remote) > 9
        for source in s.cuts:
            chart = s.chart(source)[0]
            i, j = np.array(chart.seams).T
            edge = np.arange(len(i))
            D = sparse.coo_matrix(
                (
                    np.r_[np.ones(len(i)), -np.ones(len(i))],
                    (np.r_[i, j], np.r_[edge, edge]),
                )
            ).tocsr()
            solve = sparse.linalg.factorized((D @ D.T)[1:, 1:].tocsc())
            rows, cols, signs = zip(
                *[
                    (i, j, z)
                    for j, face in enumerate(chart.curl)
                    for i, z in face.items()
                ]
            )
            C = sparse.coo_matrix(
                (signs, (rows, cols)), shape=(len(i), chart.faces)
            ).tocsr()[:, 1:]
            assert (D @ C).nnz == 0
            field = sparse.linalg.factorized((C.T @ C).tocsc())
            p, v, w, _ = probes[1]
            a = np.zeros(len(edge))
            for x, y in [(p, v), (v, w)]:
                a[chart.index[tuple(sorted((x, y)))]] = 1 if x < y else -1
            for q, counters in [(-3, (1, 1, 1)), (1, (1, 1, -3))]:
                arms = []
                for owner in (p, w):
                    rho = np.zeros(D.shape[0])
                    rho[owner] = q
                    rho[list(remote)] = counters
                    e = D[1:].T @ solve(rho[1:])
                    assert np.max(abs(D @ e - rho)) < 2e-10
                    arms.append(e)
                resid = arms[0] - q * a - arms[1]
                assert np.max(abs(resid + q * (C @ field(C.T @ a)))) < 2e-10


def test_recoil_and_change_of_preparation():
    s = sphere.Survey(3)
    probe = s.packet(5)
    vac = sphere.Vacuum(s.chart("row")[0])
    x = {i: sum(s.dp[f] for f in s.faces[i]) * boundary.HEIGHT / 3 for i in vac.graph}
    assert (
        min(
            nx.multi_source_dijkstra_path_length(nx.Graph(s.full.seams), list(probe))[v]
            for v in (895, 893, 892)
        )
        > 9
    )
    q = -3

    # Launch amplitudes and two hops at all sites, including returns.
    def F(path):
        z = sum(vac.kick(i, j) for i, j in zip(path, path[1:]))
        return math.exp(-(q**2) * np.dot(z, z) / (4 * boundary.KAPPA))

    def direct(signs, k):
        a = dict(zip(probe, np.cumprod([1, *signs]) / 2, strict=True))
        energy, mobility, acceleration = 0.0, 0.0, 0.0
        for i, j in product(probe, repeat=2):
            if j in vac.graph[i]:
                w = -a[i] * a[j] * F([i, j]) / 2
                energy += w * math.cos(k * (x[i] - x[j]))
                mobility -= w * (x[i] - x[j]) ** 2
            for v in nx.common_neighbors(vac.graph, i, j):
                acceleration -= (
                    a[i] * a[j] * F([i, v, j]) * (x[i] + x[j] - 2 * x[v]) / 4
                )
        return np.array([energy, mobility, acceleration])

    expected = vac.release(probe)[str(q)]
    for phase in (0, 0.2, -1.4, math.pi):
        a = direct((1, 1, 1), phase)
        b = direct((-1, -1, -1), phase)
        one = (2 * a + b) / 3
        two = np.mean(
            [direct(t, phase) for t in ((-1, 1, 1), (1, -1, 1), (1, 1, -1))], axis=0
        )
        assert expected["inward"] < 0
        assert a[1] == approx(expected["mobility"], abs=1e-13)
        assert a[2] == approx(-expected["inward"], abs=1e-13)
        assert one[:2] == approx(two[:2], abs=1e-13)
        assert one[1] == approx(a[1] / 3, abs=1e-13)
        assert one[2] == approx(a[2], abs=1e-13)
        assert two[2] == approx(-a[2] / 3, abs=1e-13)


def test_limits_and_receipts():
    data = json.loads((sphere.HERE / "measurements.json").read_bytes())
    for sample in data["flat"]["measurements"]:
        cloud = sample["neutral_single_cloud"]
        assert 0 < cloud["inward_plus_vacancy"] < cloud["inward"]
        assert sample["tags"]["0"]["mobility"] == 1 / 8
        assert sample["tags"]["0"]["inward"] == 0
    for q in ("1", "-3"):
        z = sample["tags"][q]
        assert z["scaled_inward"] == approx(z["limit"], rel=0.0005)
    for sphere_data in data["spheres"]:
        c = sphere_data["charts"]
        assert (
            c["row"]["vacuum_energy"]
            < c["point"]["vacuum_energy"]
            < c["whole"]["vacuum_energy"]
        )
        for name, rows in sphere_data["matched"].items():
            for row in rows:
                d = row["toward_row"]
                assert d["0"] == 0
                assert (
                    (d["1"] > 0 and d["-3"] > 0)
                    if name == "row"
                    else (d["1"] < 0 and d["-3"] < 0)
                )
        for j, trace in enumerate(c["whole"]["traces"]):
            for q in ("1", "-3"):
                shifts = [
                    c[name]["traces"][j]["readings"][q]["shift"]
                    for name in ("point", "whole", "row")
                ]
                assert min(np.diff(shifts)) > 20 * trace["shift_error_bound"]
