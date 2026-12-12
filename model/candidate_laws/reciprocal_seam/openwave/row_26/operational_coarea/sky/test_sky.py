"""Reconstruct each witness from an independent spectral and angular calculation."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.csgraph import maximum_flow

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.sky import (
    measure as m,
)

data = json.loads((m.HERE / "record.json").read_text())


def independent(c):
    # Recover every angular triangle by l'Huilier's formula using side lengths.
    gram = c.C.toarray().T @ c.C.toarray()
    z, u = np.linalg.eigh(gram / (18 * np.sqrt(np.outer(c.area(), c.area()))))
    directions = u[:, 1:4] / np.linalg.norm(u[:, 1:4], axis=1)[:, None]
    t = c.face.reshape(-1, 3)
    x = directions[t]
    sides = np.arccos(np.clip((x * np.roll(x, 1, axis=1)).sum(axis=2), -1, 1))
    s = sides.sum(axis=1) / 2
    r = np.tan(s / 2) * np.tan((s[:, None] - sides) / 2).prod(axis=1)
    a = np.arctan(np.sqrt(np.maximum(r, 0))) / np.pi
    a[np.any(t == np.roll(t, 1, axis=1), axis=1)] = 0
    assert abs(sum(a) - 1) < 1e-10
    powers = m.read.spectral_area(z) @ (u**2).T
    return t, a, powers


def uncovered(t, angles, areas):
    """Scaled integral max flow from triangle supplies to face demands."""
    H, J = len(t), len(areas)
    n = H + J
    units = 10**8
    graph = sparse.lil_matrix((n + 2, n + 2), dtype=np.int64)
    graph[n, :H] = np.floor(angles * units).astype(int)
    for j, tri in enumerate(t):
        graph[j, H + tri] = units
    graph[H:n, n + 1] = np.floor(areas * units).astype(int)[:, None]
    return 1 - maximum_flow(graph.tocsr(), n, n + 1).flow_value / units


@pytest.mark.collider
def test_each_face():
    assert (
        sha256((m.pulse.HERE / "listen.json").read_bytes()).hexdigest()
        == data["source"]
    )
    build, _, _ = m.pulse.collider()
    for panel in data["panels"]:
        home = panel["home"]
        w, peers = m.pulse.release({59: 1, 22: 2}[home], home)
        if panel["full"]:
            w["enrolled"][:] = True
        assert [r["closed"] for r in panel["masks"]] == [None, *peers]
        totals = []
        for record in panel["masks"]:
            closed = record["closed"]
            net = (
                m.pulse.open_all(w, home)
                if closed is None
                else m.pulse.enroll(w, home, closed)
            )
            c = build(net, observer=home)
            tri, angles, areas = independent(c)
            totals.append(areas.sum(axis=1))
            np.testing.assert_allclose(totals[-1], record["total"], atol=1e-6, rtol=0)
            for a, r in zip(
                [c.area(), *areas], [record["corner"], *record["filters"]], strict=True
            ):
                i = r["face"]
                targets = a / sum(a)
                witnesses = np.flatnonzero((tri == i).any(axis=1))
                assert witnesses.tolist() == r["owners"]
                coverage = sum(angles[witnesses])
                np.testing.assert_allclose(
                    [targets[i], coverage, targets[i] / coverage],
                    [r["share"], r["angle"], r["bound"]],
                    rtol=1e-7,
                )
                deficit = uncovered(tri, angles, targets)
                assert abs(deficit - r["unmatched"]) < 6e-6
                if panel["full"]:
                    assert deficit < 6e-6 and r["bound"] < 1
                else:
                    assert deficit > 0.007 and r["bound"] > 1
                    if home == 22:
                        assert witnesses.tolist() == [120, 184, 196, 256, 276]
                        assert r["bound"] > 4.79
                        if r != record["corner"]:
                            assert r["bound"] > 7.65
        a, y, b, c = totals
        loss = (225 * a + 31 * b + 31 * c) / 287 - y
        assert np.min(loss) > 0.83
        np.testing.assert_allclose(panel["loss_per_p"], loss, rtol=1e-7)
        np.testing.assert_allclose(
            panel["paired_loss_per_p"], m.read.adjacent(loss), atol=1e-7
        )


def test_quadratic_concentration():
    tetra = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
    np.testing.assert_allclose(tetra.mean(axis=0), 0, atol=1e-14)
    np.testing.assert_allclose(tetra.T @ tetra / 4, np.eye(3) / 3, atol=1e-14)
    # Sharp nonnegative control. Normalized mean one on the sky.
    np.testing.assert_allclose(
        (1 + 3 * tetra @ tetra[0]) ** 2 / 4, [4, 0, 0, 0], atol=1e-14
    )
    # A positive, more concentrated higher-order example breaks the bound.
    assert 9 * ((1 + tetra[0] @ tetra[0]) / 2) ** 8 > 8.9


def test_trace_direction():
    # Ricci diag(t,x,y,z). Add a multiple of the metric, fixing every null projection.
    def geometry(t, x, y, z):
        J = t + (x + y + z) / 3
        D = 2 * np.pi / 3 * J
        G = (t + x + y + z) / 2
        P = 4 * np.pi / 15 * G
        assert abs(P - (3 * D / 5 - 4 * np.pi / 15 * t)) < 1e-14
        return D, P

    a, b = geometry(1, 2, 3, 4), geometry(-1, 4, 5, 6)
    assert a[0] == b[0] and a[1] != b[1]
