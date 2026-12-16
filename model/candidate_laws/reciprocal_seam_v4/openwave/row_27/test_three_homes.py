"""Replay all 50 distinct links and the signed mirrors by the two field updates."""

from fractions import Fraction
from itertools import combinations
import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import three_homes as h


@pytest.fixture(scope="module")
def receipt():
    data = json.loads(h.OUT.read_text())
    assert h.report() == data
    return data


def test_selected_stations(receipt):
    data = h.screen_inputs.read()
    counts = {n: np.array(row) for n, *row in data["routes"]}
    marks = receipt["receivers"]
    xyz = []
    for report, pair in zip(receipt["reports"], marks, strict=True):
        j = data["ids"].index(report)
        assert sorted(pair) == data["pairs"][j]
        (u, v, w), (x, y, z) = [counts[n] for n in pair]
        assert u + v + w == x + y + z == 1 and w == z and u - v < x - y
        xyz.append([-w, (u - v + x - y) // 2, (x - y - u + v) // 2])
    coords = np.asarray(xyz) - xyz[0]
    assert len(set(map(tuple, coords))) == 17
    assert np.array_equal(abs(coords[1:4]), 2 * np.eye(3))
    assert np.all(abs(coords[4]) == 2)
    pairs = list(combinations(range(1, 5), 2))
    for k, (i, j) in enumerate(pairs):
        assert np.array_equal(coords[i] + coords[j], coords[5 + k])
        assert np.array_equal(-2 * coords[11 + k], coords[5 + k])
    # Quadratic evaluations of a symmetric form on the six oriented normals.
    normals = [np.cross(coords[i], coords[j]) / 4 for i, j in pairs]
    basis = [np.outer(v, v)[np.triu_indices(3)] for v in normals]
    assert abs(abs(np.linalg.det(basis)) * 8 - receipt["directions"]) < 1e-12
    assert receipt["directions"] == 8
    vectors = [
        (counts[y["mirror"]] - counts[y["home"]]).tolist()
        for y in receipt["returns"][0]
    ]
    assert vectors == receipt["displacements"]
    assert vectors[::2] == [vectors[5], vectors[1], vectors[3]]


@pytest.fixture(scope="module")
def instrument(receipt):
    ports, areas = h.field.chart()
    names, _, parity = h.screen_patch.read()
    # One row per seam in the direction out of the even mark.
    rows = {
        (int(n), k): r
        for n in names[parity == 0]
        for k, r in enumerate(ports.get(n, ()))
        if r
    }
    ix = {key: i for i, key in enumerate(rows)}
    entries = [(ix[key], p, v) for key, row in rows.items() for p, v in row.items()]
    i, j, v = zip(*entries, strict=True)
    c = csr_matrix((v, (i, j)), shape=(len(rows), len(areas)), dtype=float)
    area = np.array(areas)
    boundary = np.flatnonzero(c[:, area < 0].getnnz(axis=1))
    c = c[:, area > 0]
    area = area[area > 0]
    for n in set(np.ravel(receipt["receivers"])):
        assert all(ix[n, k] not in boundary for k in range(3))
        local = c[[ix[n, k] for k in range(3)]]
        assert np.linalg.matrix_rank((local @ local.T).toarray()) == 2

    def replay(inputs, steps, mirror=None, sign=0):
        # E is the electric half difference of opposite kicks on the same
        # stopped background. A fixed mirror sign preserves linearity.
        flux = c[inputs].T.toarray()
        electric = np.zeros((len(ix), len(inputs)))
        if mirror is not None:
            reply = c[mirror].T.toarray()
        for _ in range(steps):
            assert not electric[boundary].any()
            flux -= c.T @ electric / 3
            electric += c @ (flux / (3 * area[:, None]))
            if mirror is not None:
                flux += sign * reply * electric[mirror, np.arange(len(inputs))]
            yield electric

    return ix, replay


def test_all_link_onsets(receipt, instrument):
    ix, replay = instrument
    pair = receipt["receivers"]
    marks = sorted(set(np.ravel(pair)))
    assert len(marks) == 22
    slots = [ix[n, k] for n in marks for k in range(3)]
    steps = np.stack([e[slots] for e in replay(slots, 5)])
    blocks = steps.reshape(5, len(marks), 3, len(marks), 3)
    np.testing.assert_allclose(steps, steps.transpose(0, 2, 1), atol=2e-13, rtol=0)
    peaks = np.max(abs(blocks), axis=(2, 4))
    found = {}
    for i, j, a, b in receipt["legs"]:
        for u, v, t in zip(pair[i], pair[j], (a, b), strict=True):
            if u == v:
                assert t == 0
                continue
            p = peaks[:, marks.index(u), marks.index(v)]
            assert np.all(p[: t - 1] < 2e-13) and p[t - 1] > 2e-4
            found[tuple(sorted((u, v)))] = p[t - 1]
    assert len(found) == receipt["unique_nontrivial_legs"] == 50
    assert abs(min(found.values()) - float(Fraction(receipt["least_peak"]))) < 2e-13


def test_signed_returns(receipt, instrument):
    ix, replay = instrument
    rows = sum(receipt["returns"], [])
    assert len(rows) == 12
    inputs = [ix[r["home"], 2] for r in rows]
    mirrors = [ix[r["mirror"], r["slot"]] for r in rows]
    signals = []
    for sign in (-1, 1):
        signals.append(
            np.stack(
                [e[inputs, np.arange(12)] for e in replay(inputs, 4, mirrors, sign)]
            )
        )
    contrast = (signals[1] - signals[0]) / 2
    direct = np.stack([e[mirrors, np.arange(12)] for e in replay(inputs, 2)])
    for j, r in enumerate(rows):
        k = [4, 4, 4, 4, 2, 4][j % 6]
        assert k == r["write"] and r["slot"] == j // 6
        assert np.all(abs(contrast[: k - 1, j]) < 2e-13)
        assert abs(contrast[k - 1, j] - float(Fraction(r["return_strength"]))) < 2e-13
        assert np.all(abs(direct[: k // 2 - 1, j]) < 2e-13)
        assert abs(direct[k // 2 - 1, j] - float(Fraction(r["tap"]))) < 2e-13
