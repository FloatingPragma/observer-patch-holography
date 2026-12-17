"""Exact loop prices on both scatter routes and a native coherent control."""

from collections import Counter

import numpy as np
import pytest

from ...research.holography.common.settled.scatter import radii as r

EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7))
P = np.diag([1, 1, 0])
M = np.array([[1, -1j, 1 - 1j], [1j, 1, 1 + 1j], [1 + 1j, 1 - 1j, 0]])
CODE = np.eye(8)[:, [0, 2, 4]] + np.eye(8)[:, [1, 3, 5]] * [-1, -1, 1]


def prices(word):
    """Scaled Gaussian integers. Check every halving before using it."""
    u = np.eye(8, dtype=complex) * 256
    total = np.zeros((3, 3), complex)
    left, right = np.array(EDGES).T
    menu = []
    for k in (*word, None):
        assert np.max(np.abs(u.real)) <= 256 and np.max(np.abs(u.imag)) <= 256
        d = (u[left] - u[right]) @ CODE
        # CODE omits sqrt(2). Every integer intermediate is below 2**34.
        menu.append(2 * d.conj()[:, :, None] * d[:, None, :])
        if k is None:
            break
        total += menu[-1][k]
        i, j = EDGES[k]
        step = (u[i] - u[j]) * (1 + 1j)
        assert not np.any(step.real % 2) and not np.any(step.imag % 2)
        u[i] -= step / 2
        u[j] += step / 2
    return u / 256, total / (4 * 256**2), np.array(menu) / 256**2


def pad(word, placements):
    seq = []
    for n, k in enumerate((*word, None)):
        for index, edge in placements:
            if index == n:
                seq.extend([edge] * 4)
        if k is not None:
            seq.append(k)
    assert Counter(seq) == Counter(word) + Counter(
        e for _, e in placements for _copy in range(4)
    )
    return seq


def separate(name, h):
    q = h[..., 0, 1]
    z = h[..., 0, 2]
    if name == "centre":
        return (
            (h[..., 0, 0] - h[..., 1, 1]).real
            - 2 * q.imag
            - z.real
            + z.imag
            + 2 * h[..., 1, 2].real
        )
    return q.real - q.imag + z.imag


@pytest.mark.parametrize(
    "name,a,b,high,low",
    [
        ("centre", 7, 29, (36, 50), (33, 29)),
        ("plus", 20, 6, (30, 38), (10, 6)),
    ],
)
def test_scalar_minimum_and_two_loop_interval(name, a, b, high, low):
    word = r.BALANCED[name]
    assert len(word) == 54
    u, t, menu = prices(word)
    actual, arrived = r.echo.budget(
        r.echo.packed(word), r.echo.basis(r.echo.COMPLEMENT)
    )
    r.delivery.close(t, actual, 1e-11)
    r.delivery.close(u @ CODE / np.sqrt(2), arrived, 1e-11)
    exposure, _ = r.echo.budget([r.echo.LEFT, r.echo.RIGHT], arrived)
    r.delivery.close(exposure, 2 * P, 1e-11)
    # These four disjoint odd projectors commute and keep one another fixed.
    assert r.echo.LEFT + r.echo.RIGHT == (0, 2, 4, 6)
    np.testing.assert_array_equal(menu[-1, ::2].sum(axis=0) / 4, 2 * P)
    h = t + 2 * P
    np.testing.assert_array_equal(h.diagonal(), [19, 19, 5])

    # Every prefix and every enrolled edge, including repeated placements.
    j = int(name == "plus")
    gain = (menu[..., 2, 2] - menu[..., j, j]).real
    assert gain.max() == 2 and np.all(menu[gain == 2, 0, 1] == 0) and h[0, 1] != 0
    assert separate(name, h) == separate(name, t) == 1
    assert np.min(separate(name, menu[:, 3])) == 0
    np.testing.assert_array_equal(menu[b, 3], np.diag([0, 0, 2]))
    np.testing.assert_array_equal(menu[a, 3] - menu[b, 3], M)
    for count in (0, 2):
        v, s, _ = prices(pad(word, [(a, 3)] * count + [(b, 3)] * (7 - count)))
        np.testing.assert_array_equal(v, u)
        np.testing.assert_array_equal(s, t + 7 * menu[b, 3] + count * M)
        np.testing.assert_array_equal(s.diagonal(), [17 + count, 17 + count, 19])

    # Full Hermitian identity, including both quadratures of all three pairs.
    for (db, ac), mult in ((high, 4), (low, 2)):
        v, s, _ = prices(pad(word, [(db, 0), (ac, 2)]))
        np.testing.assert_array_equal(v, u)
        np.testing.assert_array_equal(s - t, mult * P)


def test_physical_sign_reversal_and_stopped_readers():
    r.delivery.check()
    assert tuple(tuple(r.path.HOMES[i] for i in e) for e in EDGES) == r.path.EDGES
    effects = {k: r.delivery.branches(k // 2)[2] for k in (0, 2)}
    swap = r.path.walk(r.path.visit(4, 2) * 2)
    effects[3] = swap.conj().T @ effects[2] @ swap
    for k, odd in effects.items():
        i, j = EDGES[k]
        diff = np.eye(8)[i] - np.eye(8)[j]
        r.delivery.close(odd, np.outer(diff, diff) / 2)

    pre = r.echo.coherent((0, 1))
    for extra, slope in ((0, 3), (2, -1)):
        launch = r.echo.strip(pre + (0,) * extra)[:, 0]
        z = np.array([-1j if extra == 0 else 1j, 0, 1]) / np.sqrt(2)
        r.delivery.close(launch, CODE @ z / np.sqrt(2))
        assert abs(z.conj() @ (2 * M) @ z - slope) < 1e-12
        for name, a, b, high, low in (
            ("centre", 7, 29, (36, 50), (33, 29)),
            ("plus", 20, 6, (30, 38), (10, 6)),
        ):
            arms = []
            for shots in (
                ((a, 3),),
                ((b, 3),),
                tuple(zip(high, (0, 2), strict=True)),
                tuple(zip(low, (0, 2), strict=True)),
            ):
                value = 0
                for n, k in shots:
                    v = r.path.walk(r.BALANCED[name][:n]) @ launch
                    value += v.conj() @ effects[k] @ v
                arms.append(value)
            assert abs(16 * (arms[0] - arms[1]) - slope) < 1e-10
            assert abs(8 * (arms[2] - arms[3]) - 1) < 1e-10
