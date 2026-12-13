"""Independent exchange formulas and exact rational predictions."""

import numpy as np

from . import study as s


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)


def test_every_wait_formula():
    a, b = np.eye(3)[[1, 0, 2]], np.eye(3)[[0, 2, 1]]
    first, last = [(np.eye(3) - 1j * x) / np.sqrt(2) for x in (a, b)]
    v = np.array([1, -2, 1]) / np.sqrt(6)
    odd = np.array([1, 0, -1]) / np.sqrt(2)
    for k in range(24):
        angle = k * np.arccos(3 / 4)
        u, z = np.cos(angle), np.sin(angle) / np.sqrt(7)
        check(abs(odd @ v) ** 2, 3 * z * z)
        check(abs(odd @ first @ v) ** 2, 3 * (u - z) ** 2 / 8)
        v = last @ first @ v


def test_dual_and_addition():
    fundamental, dual, tag = s.currents()
    check(dual, -fundamental.conj())
    swap = np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    for code in (fundamental, dual):
        c, a = s.contract(code)
        check(c, np.eye(3) * 4 / 3)
        check(a, swap - np.eye(9) / 3)
        check(a + np.eye(9) - swap, np.eye(9) * 2 / 3)
        iso = np.kron(s.ODD, s.ODD)
        swapped = iso.reshape(3, 3, 3, 3, 9).swapaxes(1, 2).reshape(81, 9)
        check(iso.T @ swapped, (np.eye(9) + swap) / 4)
    c, a = s.contract(tag)
    check(c, np.eye(6) * 21 / 10)
    identity = np.eye(36).reshape(3, 2, 3, 2, 36)
    check(
        a + 4 * np.eye(36) / 5,
        (identity.swapaxes(0, 2) + identity.swapaxes(1, 3)).reshape(36, 36),
    )


def test_floor_and_order():
    c, dual, tag = s.currents()
    v = np.kron(s.DET, np.array([1, -2, 1]) / np.sqrt(6))
    for code, bit, target, scale in [
        (c, None, s.DET, 3),
        (dual, None, s.DET, 3),
        (tag, 0, v, 5),
        (tag, 1, v, 5),
    ]:
        plus = s.path(code, 1, bit)
        minus = s.path(code, -1, bit)
        for family, expected in (
            (plus, [24, 20, 16] if scale == 3 else [63, 49, 40]),
            (minus, [24, 22, 20] if scale == 3 else [63, 57, 51]),
        ):
            check([np.linalg.eigvalsh(m)[0] * scale for m in family], expected)
        e = np.linalg.eigvalsh(plus[-1])
        check(plus[-1] @ target, e[0] * target)
        check(e[1] - e[0], 1)
        assert np.vdot(target, minus[-1] @ target).real > e[0] + 2
    for sign in (1, -1):
        check(s.path(tag, sign, 0), s.path(tag, sign, 1))
    check(s.physical(), [1, 0.5, 0])
    check(
        s.switched(),
        [
            [1 / 6, 4 / 6, 1 / 6, 1],
            [10 / 24, 13 / 24, 1 / 24, 13 / 16],
            [1 / 24, 13 / 24, 10 / 24, 13 / 16],
        ],
    )
