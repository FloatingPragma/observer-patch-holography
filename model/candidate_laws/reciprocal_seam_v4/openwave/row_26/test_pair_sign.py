"""Signed angle on a known pair, using only local labels and X and Y signs."""

from itertools import combinations

import numpy as np
import pytest

from . import mechanical_wall as wall, one_visit

BASES = tuple(one_visit.bases())
IDENTITY = np.eye(9)
S = IDENTITY[np.arange(9).reshape(3, 3).T.ravel()]


def rays(bases):
    for basis in bases:
        for a, b in combinations(basis.T, 2):
            ab = np.kron(a, b)
            ba = np.kron(b, a)
            x = [np.conj(a + sign * b) / np.sqrt(2) for sign in (1, -1)]
            y = [np.conj(a + sign * 1j * b) / np.sqrt(2) for sign in (1, -1)]
            yield ab, ba, np.kron(x, y)


def effects(theta, bases):
    """Sum all scored branches of the two separate terminal measurements."""
    u = np.cos(theta) * IDENTITY + 1j * np.sin(theta) * S
    result = np.zeros((3, 9, 9), complex)
    for ab, ba, detector in rays(bases):
        for first, reversed_word, sign in [(ab, ba, -1), (ba, ab, 1)]:
            pre = np.outer(first, first.conj())
            after = u @ first
            clicks = abs(detector @ after) ** 2
            assert abs(clicks.sum() - 1) < 1e-13
            signed = sign * np.dot([1, -1, -1, 1], clicks)
            flip = abs(np.vdot(reversed_word, after)) ** 2
            result += np.array([1, signed, flip])[:, None, None] * pre
    return result / (3 * len(bases))


@pytest.mark.parametrize("angle", [np.pi / 4, -np.pi / 4, 0, np.pi / 2, -0.36, 0.36])
def test_all_pair_inputs(angle):
    for n in (1, 2, 4):
        accept, signed, flip = effects(angle, BASES[:n])
        np.testing.assert_allclose(
            signed, np.sin(2 * angle) * accept, rtol=0, atol=1e-13
        )
        np.testing.assert_allclose(
            flip, np.sin(angle) ** 2 * accept, rtol=0, atol=1e-13
        )
        floor = {1: 0, 2: (1 - 1 / np.sqrt(3)) / 6, 4: 1 / 6}[n]
        assert abs(np.linalg.eigvalsh(accept)[0] - floor) < 1e-13
        if n == 4:
            np.testing.assert_allclose(
                accept, (3 * IDENTITY - S) / 12, rtol=0, atol=1e-13
            )


def test_pair_settings():
    # Eq_j projects onto the three equal labels in basis j.
    frames = [np.column_stack([np.kron(r, r) for r in b.T]) for b in BASES]
    overlap = frames[0].conj().T @ frames[1]
    np.testing.assert_allclose(3 * overlap.conj().T @ overlap, np.eye(3), atol=1e-14)
    np.testing.assert_allclose(
        sum(x @ x.conj().T for x in frames), IDENTITY + S, atol=1e-14
    )
    assert abs(effects(np.pi / 4, BASES[:1])[0, 0, 0]) < 1e-14


def test_direct_central_visit():
    # Rows on 290 and 481, retaining arbitrary spectators and mixture columns.
    order = np.moveaxis(wall.s.GRID, (2, 3), (0, 1)).reshape(9, -1)
    counts = {
        "dephased": 14,
        "outer": 14,
        "middle": 14,
        "inner": 16,
        "even_inner": 12,
        "three": 12,
        "unmoved_marker_at_288": 12,
    }
    for name, z in one_visit.tables():
        expected = counts[name] / 72
        a = b = w = erased = reversed_y = 0
        for ab, ba, detector in rays(BASES):
            for pre, post, sign in [(ab, ba, -1), (ba, ab, 1)]:
                branch = np.empty_like(z)
                branch[order] = np.einsum("i,j,jkl->ikl", pre, pre.conj(), z[order])
                y = wall.turn(branch, wall.B)[order].reshape(9, -1)
                a += np.linalg.norm(y) ** 2 / 12
                w += np.linalg.norm(post.conj() @ y) ** 2 / 12
                ports = detector @ y
                weights = sign * np.array([1, -1, -1, 1]) / 12
                b += weights @ np.sum(abs(ports) ** 2, axis=1)
                reversed_y += weights @ np.sum(abs(ports[[1, 0, 3, 2]]) ** 2, axis=1)
                for tag in (pre, post):
                    marked = np.outer(tag, tag.conj() @ y)
                    erased += weights @ np.sum(abs(detector @ marked) ** 2, axis=1)
        np.testing.assert_allclose(
            [a, b, w, erased, reversed_y],
            [expected, expected, expected / 2, 0, -expected],
            rtol=0,
            atol=1e-13,
        )
