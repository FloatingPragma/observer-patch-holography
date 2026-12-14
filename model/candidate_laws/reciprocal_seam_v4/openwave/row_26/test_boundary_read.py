"""End measurements versus the full local map and held interior readings."""

from fractions import Fraction as R
import json
import numpy as np
from . import boundary_read as b
from . import six_radii as s

DATA = json.loads(b.OUT.read_bytes())


def test_all_operators_and_tomography():
    # The two sides act on disjoint pairs after the middle turn. Check each
    # full two-input effect, including the action on off-diagonal entries.
    effects = []
    for j, first in enumerate(b.guide.bases()):
        for k, last in enumerate(b.guide.bases()):
            measured = b.receiver(first, last)
            effects.append(measured.reshape(9, -1))
            expected = np.array(
                [
                    [
                        np.kron(
                            np.outer(v, v.conj()), (b.EYE + np.outer(w, w.conj())) / 4
                        )
                        for w in last.T
                    ]
                    for v in first.T
                ]
            )
            np.testing.assert_allclose(measured, expected, atol=1e-14, rtol=0)
            bare = b.receiver(first, last, False)
            if j == k:
                np.testing.assert_allclose(bare, expected, atol=1e-14, rtol=0)
            else:
                assert np.linalg.norm(bare - expected) > 0.05
    assert np.linalg.matrix_rank(np.concatenate(effects)) == 81
    assert (
        np.linalg.matrix_rank(
            [np.outer(v, v.conj()).ravel() for f in b.guide.bases() for v in f.T]
        )
        == 9
    )


def test_held_angles_and_subspace_control():
    assert b.read() == DATA
    p = DATA["cases"]
    assert [p[k]["Q_pair"] for k in ("core+", "core-", "phase+", "phase-")] == [
        "1",
        "3",
        "2",
        "1",
    ]
    assert p["core+"]["raw_v_u_w"] == ["11/32", "11/32", "11/32"]
    assert p["core-"]["raw_v_u_w"] == ["11/32", "5/16", "11/32"]
    # Locality lower bound. Before the last B, even the joint outer four
    # holders' initial reduction agrees. The sign becomes visible at three.
    vectors = dict(b.controls())

    def margins(z):
        x = z.reshape(9, 9, 9).swapaxes(1, 2).reshape(81, -1)
        return x @ x.conj().T

    np.testing.assert_array_equal(margins(vectors["core+"]), margins(vectors["core-"]))


def test_arbitrary_input_and_missing_information():
    rng = np.random.default_rng(19)
    tables = [b.receiver(v, v, False).reshape(9, -1) for v in b.guide.bases()]
    z = rng.normal(size=(729, 3)) + 1j * rng.normal(size=(729, 3))
    z /= np.linalg.norm(z)
    _, p, rows = b.record(z, tables)

    def odd(x, k):
        return np.linalg.norm(x - x[s.SWAP[k]]) ** 2 / 4

    u = (z + 1j * z[s.SWAP[2]]) / (1 + 1j)
    np.testing.assert_allclose(p, [odd(u, 1), odd(z, 2), odd(u, 3)], atol=1e-13, rtol=0)
    # Exact cross entropy, not a finite-difference slope.
    slope = -np.mean((rows - b.REF) @ np.log(b.REF)) / 9
    np.testing.assert_allclose(slope, -np.log(2) * (2 * p.sum() - 2) / 576, atol=1e-14)
    assert (
        abs(
            np.linalg.det(
                np.array(
                    [
                        [float(R(x)) - 1 / 3 for x in DATA["cases"][k]["odd_l_c_r"]]
                        for k in ["core+", "core-", "phase+"]
                    ]
                )
            )
        )
        > 1e-5
    )


def test_non_fit_bulk_tickets():
    # Check the actual short local register in each of the four bases.
    rng = np.random.default_rng(23)
    v = rng.normal(size=729) + 1j * rng.normal(size=729)
    v /= np.linalg.norm(v)
    w = (v + 1j * v[s.SWAP[2]]) / (1 + 1j)

    def local_slope(x, edge):
        subtotal = 0.0
        for basis in b.guide.bases():
            words = x.reshape((3,) * 6)
            for a in (edge, edge + 1):
                words = np.moveaxis(
                    np.tensordot(basis.conj().T, words, axes=(1, a)), 0, a
                )
            p = abs(words.ravel()) ** 2
            labels = np.indices((3,) * 6).reshape(6, 729)
            changed = 0.5 * p[labels[edge] != labels[edge + 1]].sum()
            subtotal += (changed - 1 / 3) * np.log(2) / 4
        return subtotal

    H = (
        36 * local_slope(v, 2) + 36 * local_slope(w, 1) + 36 * local_slope(w, 3)
    ) / 2400
    tables = [b.receiver(x, x, False).reshape(9, -1) for x in b.guide.bases()]
    raw, _, rows = b.record(v[:, None], tables)
    E = -np.mean((rows - b.REF) @ np.log(b.REF)) / 9
    weighted = (raw @ [1, 4, 1] / 6 - 1 / 3) * np.log(2) / 9
    assert abs(H) > 1e-7
    assert abs(H + 27 / 25 * E) < 1e-15 and abs(H + 81 / 50 * weighted) < 1e-15


def test_local_inverse_for_all_matrix_units():
    # Product of two 9-entry frames and two 81-entry frames spans all six words.
    # First check the two-input reconstruction with actual mismatch electronics.
    channel = np.zeros((81, 81), complex)
    single = np.zeros((9, 9), complex)
    for f in b.guide.bases():
        for v in f.T:
            p = np.outer(v, v.conj())
            single += np.outer((p - b.EYE / 4).ravel(), p.T.ravel())
        for g in b.guide.bases():
            effects = b.receiver(f, g)
            for i, v in enumerate(f.T):
                y = np.outer(v, v.conj()) - b.EYE / 4
                for j, w in enumerate(g.T):
                    z = 4 * np.outer(w, w.conj()) - 5 * b.EYE / 4
                    channel += np.outer(np.kron(y, z).ravel(), effects[i, j].T.ravel())
    np.testing.assert_allclose(single, np.eye(9), rtol=0, atol=2e-14)
    np.testing.assert_allclose(channel, np.eye(81), rtol=0, atol=2e-14)
    # On phase-sensitive data the final basis compensation matters.
    bare = b.receiver(b.EYE, list(b.guide.bases())[1], False)
    repaired = b.receiver(b.EYE, list(b.guide.bases())[1])
    assert abs(bare - repaired).max() > 0.01


def test_one_end_appointment():
    weights = np.array([[9, 9, 9], [87, 66, 45], [333, 186, 105]])
    # Read the original ordered score on independent copies.
    for name, z in b.controls():
        slope = DATA["cases"][name]["stationary_only"]
        if slope is None:
            continue
        actual = b.guide.trial(z, b.guide.effects())
        q = np.array(actual["direct_sites"][1]) / b.guide.UNIT
        D = s.RADII * (s.COUNTS @ q) / 4
        target = (D - weights.sum(axis=1) / 3) / (2400 * s.RADII)
        observed = np.array([float(R(k)) for k in slope["end_per_ln2"]])
        np.testing.assert_allclose(3 * observed + 2 * target, 0, atol=1e-15)
    group = dict(b.controls())
    for a, c in zip(
        b.one_end_step(group["core+"])[0],
        b.one_end_step(group["core-"])[0],
        strict=True,
    ):
        assert abs(a - c) < 1e-15
