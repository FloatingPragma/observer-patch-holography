"""Independent angular checks on the twelve registered directions."""

import json
from itertools import combinations
from math import pi, sqrt

import numpy as np

from . import read as r


def frames():
    out = []
    for m in r.cell.oriented_cell_frames():
        raw = np.array(m, float).T
        out.append(raw / np.linalg.norm(raw, axis=1)[:, None])
    return out


def test_record_and_both_angular_covers():
    result = r.record()
    assert result == json.loads((r.HERE / "record.json").read_bytes())
    assert len(r.FACES) == 20 and len(r.EDGES) == 30
    for name, count, sgn in [("split_comparison", 1, 1), ("weak_comparison", 7, -1)]:
        table = result[name]
        np.testing.assert_allclose(table["edge_dots"], sgn / sqrt(5), atol=1e-10)
        np.testing.assert_allclose(table["unsigned_pi"], count / 5, atol=1e-10)
        assert table["area_in_skies"] == count
        assert table["inside"] == [count] * 4
    for answer in result["colour"]:
        assert answer["weights"][1:3] == [0.25, 0.25]
        assert abs(np.linalg.norm(answer["spare"]) - 1) < 1e-10
        assert np.linalg.norm(answer["scrambled"]) < 0.86


def test_three_colour_isometry_on_arbitrary_rays():
    basis = np.array([[1, 1j, 0], [0, 0, -sqrt(2)], [-1, 1j, 0]]) / sqrt(2)
    symmetric = np.array(
        [[1, 0, 0], [0, 1 / sqrt(2), 0], [0, 1 / sqrt(2), 0], [0, 0, 1]]
    )
    np.testing.assert_allclose(r.splitter(), symmetric @ basis, atol=1e-13)
    for spinor in (
        np.array([1, 0]),
        np.array([0, 1]),
        np.array([2, 1j]) / sqrt(5),
        np.array([1 - 1j, -0.5]) / 1.5,
    ):
        psi = np.kron(spinor, spinor)
        home = r.steer(psi)
        np.testing.assert_allclose(
            home[1], np.outer(spinor, spinor.conj()) / 4, atol=1e-13
        )
        np.testing.assert_allclose(sum(home), np.eye(2) / 2, atol=1e-13)


def test_signed_turns_and_visibility():
    col, weak, actions, words = r.chart()
    first, second = frames()
    for i in r.PORTS:
        ray, _ = r.trial(i)
        np.testing.assert_allclose(ray, first[i] * [1, -1, 1], atol=1e-13)
        for block, ports, angle in [
            (slice(0, 3), col, 2 * pi / 5),
            (slice(3, 5), weak, 4 * pi / 5),
        ]:
            u = actions[i][block, block]
            for p in r.PORTS:
                rotated = u @ ports[p] @ u.conj().T
                (k,) = [
                    k for k in r.PORTS if np.linalg.norm(ports[k] - rotated) < 1e-11
                ]
                if (p, i) in r.EDGES or (i, p) in r.EDGES:
                    values = first if ports is col else second

                    def tangent(v):
                        return v - (v @ values[i]) * values[i]

                    x, y = tangent(values[p]), tangent(values[k])
                    np.testing.assert_allclose(
                        x @ y / (np.linalg.norm(x) * np.linalg.norm(y)),
                        np.cos(angle),
                        atol=1e-12,
                    )
        # The same chart sequence transports the two projector labels.
        w = weak[0]
        for turn in words[i]:
            gate = actions[turn][3:, 3:]
            w = gate @ w @ gate.conj().T
        np.testing.assert_allclose(w, weak[i], atol=1e-13)
    for i, j in combinations(r.PORTS, 2):
        p = r.weak_echo(i, j)
        assert abs(p[0] - ((1 + second[i] @ second[j]) / 2) ** 2) < 1e-12
        assert abs(p[2] - p[3]) < 1e-12


def test_face_orientations_and_preimages():
    a, b = frames()
    for f in r.FACES:
        assert np.linalg.det(a[list(f)]) * np.linalg.det(b[list(f)]) > 0
    for rays, n in [(a, 1), (b, 7)]:
        normals = []
        for f in r.FACES:
            v = rays[list(f)]
            normals.append(np.linalg.inv(v.T))
        # No solid angle formula in this count. Check each octant.
        probe = np.random.default_rng(28).normal(size=(3, 128))
        weights = np.stack(normals) @ probe
        assert np.min(abs(weights)) > 1e-8
        np.testing.assert_array_equal((weights.min(axis=1) > 0).sum(axis=0), n)


def test_one_refinement():
    response = r.middle(frames()[0] * [1, -1, 1])
    d = 1 / sqrt(5)
    q = (1 + 3 * d) / (2 + 2 * d)
    np.testing.assert_allclose(response["odd_same"], (1 - d) / 128, atol=1e-10)
    np.testing.assert_allclose(response["odd_crossed"], (3 - 3 * d) / 256, atol=1e-10)
    np.testing.assert_allclose(response["normalized_dot"], q, atol=1e-10)
    assert response["central_share"] > 0.2862
