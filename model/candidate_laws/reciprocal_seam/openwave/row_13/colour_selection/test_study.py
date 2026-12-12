"""Check the six physical qutrits without word maps or polynomial collection."""

from fractions import Fraction as F
from itertools import permutations, product
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.colour_selection import study


TIPS = (33, 35, 14, 15, 29, 31)
PAIRS = ((0, 1), (2, 3), (4, 5))
ROOT = np.exp(2j * np.pi / 3)
FOURIER = ROOT ** np.outer(np.arange(3), np.arange(3)) / np.sqrt(3)


def alternating():
    """Three local antisymmetric basis vectors, alternated across the contacts."""
    j = np.zeros((3, 3, 3))
    for i in range(3):
        b, c = (i + 1) % 3, (i - 1) % 3
        j[i, b, c] = 1
        j[i, c, b] = -1
    target = np.zeros((3,) * 6)
    for x, y, z in permutations(range(3)):
        term = np.kron(np.kron(j[x].ravel(), j[y].ravel()), j[z].ravel()).reshape(
            (3,) * 6
        )
        target += term if (y - x) % 3 == 1 else -term
    assert np.vdot(target, target) == 48
    return j, target


J, TARGET = alternating()


def prepare(pairs, matrices):
    labels = "abcdef"
    inputs = ",".join(labels[i] + labels[j] for i, j in pairs)
    return np.einsum(inputs + "->" + labels, *matrices)


def project(tensor, flags="OOO"):
    for (a, b), flag in zip(PAIRS, flags, strict=True):
        reflection = tensor.swapaxes(a, b)
        tensor = (tensor - reflection if flag == "O" else tensor + reflection) / 2
    return tensor


def squared(v):
    return np.vdot(v, v).real


def rotations(tensor):
    return np.einsum(
        "ia,jb,kc,ld,me,nf,abcdef->ijklmn", *([FOURIER] * 6), tensor, optimize=True
    )


def sources():
    # A matching is an unordered set of unordered pairs.
    return sorted(
        {
            tuple(sorted(tuple(sorted(p[i : i + 2])) for i in (0, 2, 4)))
            for p in permutations(range(6))
        }
    )


def rows():
    result = study.selection(PAIRS)
    indexed = {
        tuple(tuple(TIPS.index(v) for v in p) for p in r["pairs"]): r
        for r in result["cases"]
    }
    assert sorted(indexed) == sources() and len(indexed) == 15
    assert sum(bool(r["sign"]) for r in indexed.values()) == result["crossed"] == 8
    return result, indexed


def test_all_projectors_and_normalized_fourier():
    result, cases = rows()
    np.testing.assert_allclose(FOURIER.conj().T @ FOURIER, np.eye(3), atol=1e-14)
    pooled = {k: 0.0 for k in result["pooled"]}
    bell = np.eye(3) / np.sqrt(3)
    for pairs, r in cases.items():
        for drift in [0, 1]:
            a = bell @ np.diag(ROOT ** (drift * np.arange(3)))
            tensor = prepare(pairs, (a, bell, bell))
            assert abs(squared(tensor) - 1) < 1e-14
            for flags in product("EO", repeat=3):
                label = "".join(flags)
                prob = squared(project(tensor, flags))
                columns = "drift_flags" if drift else "flags"
                assert abs(prob - float(F(r[columns][label]))) < 1e-14
                if not drift:
                    pooled[label] += prob / 15
            selected = project(tensor)
            if not r["sign"]:
                assert squared(selected) < 1e-24
                continue
            selected /= np.sqrt(squared(selected))
            rotated = rotations(selected)
            assert abs(squared(rotated) - 1) < 1e-14
            support = TARGET != 0
            obs = {
                "common": squared(selected[support]),
                "fourier": squared(rotated[support]),
                "overlap": abs(np.vdot(TARGET, selected)) ** 2 / 48,
            }
            for key, x in obs.items():
                assert abs(x - float(F(r["drift" if drift else "clean"][key]))) < 1e-14
            assert abs(obs["fourier"] - (1 - drift)) < 1e-14
    for label, p in pooled.items():
        assert abs(p - float(F(result["pooled"][label]))) < 1e-14
    assert abs(pooled["OOO"] - 2 / 135) < 1e-14
    assert sum(r["flags"] != r["drift_flags"] for r in cases.values()) == 4
    assert all(r["flags"] == r["drift_flags"] for r in cases.values() if r["sign"])


def test_two_bases_intersection_and_mixture():
    """Use all 48 support words, without restricting to the odd sector first."""
    labels = np.argwhere(TARGET)
    overlap = np.prod(FOURIER[labels[:, None], labels[None, :]], axis=2)
    singular = np.linalg.svd(overlap, compute_uv=False)
    np.testing.assert_allclose(singular[:2], [1, 1 / np.sqrt(3)], atol=1e-14)
    assert abs(squared(rotations(TARGET)[TARGET != 0]) - 48) < 1e-12
    p = J.reshape(3, 9).T @ J.reshape(3, 9) / 2
    rank = np.trace(p) ** 3
    answer = study.selection(PAIRS)
    assert rank / 3**6 == float(F(answer["mixed_flags"]))
    assert squared(project(TARGET)) / 48 / rank == float(F(answer["mixed_overlap"]))
    prod = np.einsum("ab,cd,ef->abcdef", *J) / np.sqrt(8)
    assert (
        abs(
            abs(np.vdot(prod, TARGET)) ** 2 / 48 - float(F(answer["independent_bound"]))
        )
        < 1e-14
    )


def test_symmetric_complex_polynomial():
    _, cases = rows()
    rng = np.random.default_rng(1383)
    for rank in (1, 2, 3, 3):
        z = rng.normal(size=(3, rank)) + 1j * rng.normal(size=(3, rank))
        a = z @ z.T  # symmetric, generally non-Hermitian
        a /= np.linalg.norm(a)
        assert np.linalg.matrix_rank(a) == rank
        for pairs, r in cases.items():
            out = project(prepare(pairs, [a] * 3))
            goal = r["sign"] * np.linalg.det(a) * TARGET / 8
            np.testing.assert_allclose(out, goal, atol=1e-13)
            if rank < 3:
                assert squared(out) < 1e-24


def contraction(a, b, c):
    return np.einsum("xij,jk,ykl,lm,zmn,ni->xyz", J, a, J, b, J, c, optimize=True)


def test_cyclic_trace_and_singular_controls():
    rng = np.random.default_rng(4783)

    def sample(r):
        z = rng.normal(size=(3, r)) + 1j * rng.normal(size=(3, r))
        w = z @ z.T
        return w / np.linalg.norm(w)

    a, b, c = sample(3), sample(3), sample(3)
    u = np.array([1, 1j, 0])
    v = np.array([0, 0, 1])
    # Even a rank-two matrix with an isotropic null vector is allowed.
    h = np.outer(u, u)
    k = np.outer(v, v)
    p = h + k
    assert np.linalg.matrix_rank(p) == 2 and not (p @ u).any()
    nonsymmetric = a + J[0]
    assert np.linalg.matrix_rank(nonsymmetric) == 3
    for mats, accepted in (
        ((a, 1j * a, -2 * a), True),
        ((a, b, c), False),
        ((a, a, b), False),
        ((h, a, b), False),
        ((p, a, b), False),
        ((sample(2), sample(2), c), False),
        ((p, h - k, h + 2 * k), False),
        ((p, p, p), False),
        ((nonsymmetric, nonsymmetric, nonsymmetric), False),
        ((nonsymmetric, nonsymmetric.T, nonsymmetric), False),
        ((J[0], J[1], J[2]), False),
    ):
        data = prepare(((1, 2), (3, 4), (5, 0)), mats)
        tensor = contraction(*mats)
        projected = np.einsum("xij,ykl,zmn,ijklmn->xyz", J, J, J, project(data))
        np.testing.assert_allclose(tensor, projected, atol=1e-13)
        residual = tensor - J * np.vdot(J, tensor) / 6
        assert bool(squared(tensor) > 1e-18 and squared(residual) < 1e-24) == accepted
    # Fix two equal nonsingular emitters. There is no invisible third matrix.
    for first in (np.eye(3), a):
        columns = np.array(
            [contraction(first, first, m).ravel() for m in np.eye(9).reshape(9, 3, 3)]
        )
        assert np.linalg.matrix_rank(columns) == 9
        # Only a one-dimensional family of third matrices has output along J.
        orthogonal = columns - np.outer(columns @ J.ravel(), J.ravel()) / 6
        assert np.linalg.matrix_rank(orthogonal) == 8
        np.testing.assert_allclose(first.ravel() @ orthogonal, 0, atol=1e-14)


def test_complete_receipt():
    expected = json.loads((study.HERE / "result.json").read_text())
    assert json.loads(json.dumps(study.run())) == expected
    assert {r["per_attempt"] for r in expected["branches"].values()} == {"1/270"}
