"""Full local operator identities, non-marker launch and broken-symmetry controls."""

import json
import numpy as np
from . import one_visit as a, six_radii as s


def test_full_local_space():
    eye = np.eye(27)
    words = np.arange(27).reshape(3, 3, 3)
    p = [
        (eye - eye[words.swapaxes(j, k).ravel()]) / 2
        for j, k in ((0, 2), (0, 1), (1, 2))
    ]
    u, r, h = a.effects()
    for x, y in zip(
        [eye + 2 * u - 4 * h, 3 * eye - 4 * r, eye - 2 * u], p, strict=True
    ):
        np.testing.assert_allclose(x, y, atol=5e-14, rtol=0)
    # A uniform blank entering a half turn carries half of the other input
    # to the output, including on each off-diagonal matrix unit.
    gate = (np.eye(9) + 1j * np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]) / (1 + 1j)
    for v in np.eye(9).reshape(9, 3, 3):
        after = gate @ np.kron(np.eye(3) / 3, v) @ gate.conj().T
        kept = np.trace(after.reshape(3, 3, 3, 3), axis1=1, axis2=3)
        np.testing.assert_allclose(
            kept, (np.trace(v) * np.eye(3) / 3 + v) / 2, atol=1e-15
        )


def test_dihedral_and_idle():
    # Ring reflections and the three-site chirality identities.
    perm = np.arange(6)
    for j in (1, 3, 0, 2, 4):
        perm[perm == j] = -1
        perm[perm == j + 1] = j
        perm[perm == -1] = j + 1
    assert np.array_equal(perm[list(s.RING)], np.roll(s.RING, -1))
    assert np.array_equal(perm[perm[perm]], np.arange(5, -1, -1))
    eye = np.eye(27)
    w = np.arange(27).reshape(3, 3, 3)
    p, q, r = [
        (eye - eye[w.swapaxes(j, k).ravel()]) / 2 for j, k in ((0, 1), (1, 2), (0, 2))
    ]
    t, u = [eye - (1 + 1j) * x for x in [p, q]]
    left = t.conj().T @ q @ t
    right = u.conj().T @ p @ u
    assert np.array_equal(left + right, (p + q) / 2 + r)
    assert np.array_equal(left + t @ q @ t.conj().T, q + r)
    assert np.array_equal(right + u @ p @ u.conj().T, p + r)


def test_projection_and_negative_control():
    v = a.three()
    for start in [1, 0]:
        x = v.copy()
        for j in range(start, 5, 2):
            x = (x + 1j * x[s.SWAP[j]]) / (1 + 1j)
        assert np.array_equal(x, -1j * v)
    data = a.read()
    assert data == json.loads(a.OUT.read_bytes())
    for name, row in data["cases"].items():
        if name == "unmoved_marker_at_288":
            assert row["Q"] == 0 and sum(row["direct_sites"][0]) == 2 * a.UNIT
            continue
        assert row["direct_sites"] == [row["inferred_sites"]] * 2
        o, m, i = row["inferred"]
        assert row["observed_links"] == [o, m, i, m, o]
        u, r, h = row["matches"]
        assert row["Q"] == 24 * a.UNIT + 16 * u - 16 * r - 40 * h
        assert row["D"] == [
            9 * (o + m + i),
            87 * o + 66 * m + 45 * i,
            333 * o + 186 * m + 105 * i,
        ]
        if name == "three":
            assert (o, m, i) == (a.UNIT // 2, a.UNIT // 2, 0)
