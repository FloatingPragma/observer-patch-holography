"""Compare to full labelled words, including the calibrated two-edge ambiguity."""

from hashlib import sha256
from itertools import combinations
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import joint as j


@pytest.mark.parametrize("sign", [1, -1])
def test_all_quadratic_forms(sign):
    # Include the two orientations of a mobile edge, a moving lower at
    # either end, simultaneous interior exchanges and the next switch.
    edges = [(0, 1), (2, 3), (4, 5), (1, 2), (3, 4)]
    service = Sector(edges, dict(enumerate([1, 0, 5, 2, 0, 3])), [1, -2, -1, 1, -1])
    assert service.exterior == (0,) * 6
    space = j.b.Space(0, 5)
    n = 4 * space.size
    projection = np.zeros((len(service.words), n))
    diam = []
    for row, word in enumerate(service.words):
        occupied = np.flatnonzero(word)
        diam.append(occupied[-1] - occupied[0])
        lower = list(occupied).index(word.index(5))
        parity = sum(a > b for a, b in combinations([x for x in word if 0 < x < 5], 2))
        projection[row, 4 * int(j.b.indices(occupied)) + lower] = (
            sign** parity / np.sqrt(6)
        )
    # Recover every Hermitian entry by polarization.
    eye = np.eye(n)
    a, b = np.triu_indices(n, 1)
    probes = np.column_stack((eye, eye[:, a] + eye[:, b], eye[:, a] + 1j * eye[:, b]))
    for layer in service.layers:
        u = expm(-1j * service._generator(layer))
        p = projection.T @ u @ projection
        np.testing.assert_allclose(u @ projection, projection @ p, atol=2e-14, rtol=0)
        for width in (4, 5):
            accept = np.array(diam) < width
            mat = projection[accept]
            final = (u @ projection)[accept]
            expected = final.conj().T @ final - mat.T @ mat
            mask = j.gates(space, [edges[k][0] for k in layer], width)

            def bank(v):
                return j.readings(v.reshape(space.size, 4, -1), mask)

            change = (bank(p @ probes) - bank(probes)) @ np.array([j.A, j.A, j.A**2])
            direct = (probes.conj() * (expected @ probes)).sum(axis=0)
            np.testing.assert_allclose(change, direct, atol=2e-10, rtol=0)


def test_contrast():
    # Restrict the full registered generator to the four words actually
    # reached. Check the two independent setting banks on those words.
    data, _, layers, _ = j.b.setup()
    control = j.contrast(data, layers[0])
    edges = [(k, k + 1) for k in [0, 2, 6, 1, 3, 4, 5]]
    word = [1, 0, 0, 0, 5, 2, 0, 3]
    sector = Sector(edges, dict(enumerate(word)), [1, 1, -1, 1, 1, -2, -1])
    assert sector.exterior == (0,) * 8
    assert sector.layers[0] == (0, 1, 2)
    idx = np.array(
        [0, sector.swaps[2, 0], sector.swaps[0, 0], sector.swaps[0, sector.swaps[2, 0]]]
    )
    for k in sector.layers[0]:
        assert set(sector.swaps[k, idx]) == set(idx)
    u = expm(-1j * sector._generator(sector.layers[0])[np.ix_(idx, idx)])
    z = complex(*control["phase_real_imag"])
    outer = np.diag([1, 0])
    odd = np.array([[1, -1], [-1, 1]]) / 2
    for s, key in ((1, "parallel"), (-1, "opposite")):
        rho = sum(
            np.outer(v, np.conj(v)) / 2
            for v in [np.kron([1, t * z], [1, t * s * z]) / 2 for t in (1, -1)]
        )
        record = control["records"][key]
        for stop, r in (("before", rho), ("after", u @ rho @ u.conj().T)):
            for x in (odd, outer):
                for m in (np.kron(x, np.eye(2)), np.kron(np.eye(2), x)):
                    assert abs(np.trace(m @ r) - 0.5) < 1e-14
            matrix = np.array(
                [
                    [np.trace(np.kron(x, y) @ r) for y in (outer, odd)]
                    for x in (outer, odd)
                ]
            )
            np.testing.assert_allclose(matrix, record[stop], atol=1e-14, rtol=0)
            assert np.max(abs(matrix[[0, 1], [1, 0]] - 0.25)) < 1e-14
            assert (
                abs(matrix[0, 0] - 0.25 if stop == "before" else matrix[1, 1] - 0.25)
                < 1e-14
            )
        assert abs(record["prediction"] - (1 - matrix[0, 0])) < 2e-11
    records = control["records"]
    assert (
        records["opposite"]["prediction"] - records["parallel"]["prediction"]
        > 0.49999999
    )
    assert (
        records["parallel"]["before"][1][1] - records["opposite"]["before"][1][1]
        > 0.000017
    )


def test_source():
    data, _, layers, _ = j.b.setup()
    raw = (j.HERE / "bound.json").read_bytes()
    source = json.loads(raw)["trials"][1]["studies"]
    receipt = json.loads((j.HERE / "joint.json").read_bytes())
    assert receipt["manifest_sha256"] == data["manifest_sha256"]
    assert receipt["guide_sha256"] == j.b.GUIDE_SHA
    assert receipt["launch_receipt_sha256"] == sha256(raw).hexdigest()
    j.b.check(j.contrast(data, layers[0]), receipt["control"])
    for name, t in receipt["trials"].items():
        inferred, partial = j.decode(t["launch"], t["before"], t["after"])
        assert len(inferred) == 84
        np.testing.assert_allclose(inferred, t["direct"], atol=2e-10, rtol=0)
        assert partial[-1] < -1
        study = source["reversed" if name == "alternating" else "1"]
        ix = 3 if name == "rapid" else 1
        ref = [q["all_seven"][ix] for q in study["series"]]
        np.testing.assert_allclose(
            [t["launch"], *inferred[6::7]], ref, atol=2e-10, rtol=0
        )
        if name == "symmetric":
            assert inferred.min() > 0.711 and inferred.argmin() + 1 == 31
        else:
            assert inferred[-1] < 0.040
