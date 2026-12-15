"""Local positive price comparisons at the two steady switch boundaries."""

from itertools import product
from math import log, sqrt

import numpy as np

from . import source_variation as s

ONE, X, Y, Z, U, V = s.BASIS
C2 = 3 * ONE - X - Y - Z
W4 = 2 * ONE - U - V
K = s.four_effect(1, 1)


def test_effects_on_every_invariant_input():
    # Balanced opposing cube roots on the singleton axis. 2L=A+i sqrt(3) B.
    words = np.array(list(product(range(3), repeat=3)))
    b = (words[:, 2] == 2).astype(int) - (words[:, 0] == 2).astype(int)
    a = 2 - 3 * b**2
    real = K * (np.outer(a, a) + 3 * np.outer(b, b))
    cross = K * (np.outer(a, b) - np.outer(b, a))
    # 36 times the unmonitored second price probability for the 8:1 mixture.
    # Compare coefficients of 1 and sqrt(3) separately by six integer traces.
    assert s.six_traces(2 * real + K - 8 * ONE - 3 * (2 * ONE - Y - Z)) == [0] * 6
    assert s.six_traces(10j * cross - 4 * ONE - 6 * C2 + 9 * W4) == [0] * 6
    t = np.exp(2j * np.pi / 3)
    np.testing.assert_allclose(
        real + 1j * sqrt(3) * cross,
        4 * s.four_effect(t.conjugate(), t),
        atol=2e-14,
        rtol=0,
    )
    # Alternatively cycle the placements on the reversed +/-i diagnostic.
    rev = s.four_effect(-1j, 1j)
    total = rev + U @ rev @ V + V @ rev @ U
    # p_bar=1/4-R+C/12, R= -1/30-C/10+3w/10.
    assert s.six_traces(10 * total - 34 * ONE - 11 * C2 + 9 * W4) == [0] * 6


def test_recorded_and_unrecorded_visits():
    p, q, r = [(ONE - swap) / 2 for swap in (X, Y, Z)]
    # The first parity can be recorded without resolving colours.
    v = p @ q @ p + (ONE - p) @ q @ (ONE - p)
    both = p @ q @ p
    np.testing.assert_array_equal(p + 2 * v, C2 / 2)
    np.testing.assert_array_equal(p + v - 2 * both, W4 / 4)
    tx, ty = [(ONE + 1j * swap) / (1 + 1j) for swap in (X, Y)]
    both_turns = ty @ tx
    np.testing.assert_array_equal(
        both_turns.conj().T @ r @ both_turns - r, (p - K / 4) / 2
    )
    assert log(2) / 3 > log(3) / 5
    assert log(2) / 3 > log(3) / (4 * sqrt(3))
    # The two bits on one copy carry a correlation absent from the marginals.
    assert np.trace((v - K / 4) @ (U - V)) != 0
    assert np.trace((v - K / 4) @ (U + V)) == 0


def test_uniform_pair_drive_and_one_steady_sine():
    # Local density tangent per unit switch rate, from the symmetry ranks.
    sym6 = sum(s.BASIS)
    alt6 = sym6 - 2 * (X + Y + Z)
    drive = (10 * ONE - 3 * sym6 - 15 * alt6) / 120
    p = (ONE - X) / 2
    v = (2 * ONE - Y - Z) / 4
    a = log(2) / 3
    b = 2 * a - log(3) / (2 * sqrt(3))
    g = sqrt(3) * log(3) / 2

    def slope(angle, weight=8):
        t = np.exp(1j * angle)
        detector = (weight * s.four_effect(t.conjugate(), t) + (9 - weight) * K) / 36
        return np.trace((a * p + b * v + g * detector) @ drive)

    k = 3 * log(3) / 10
    np.testing.assert_allclose(
        [slope(2 * np.pi / 3), slope(-2 * np.pi / 3), slope(0)],
        [-k, k, 0],
        atol=2e-15,
        rtol=0,
    )
    # Pinching the first sign on the phase-tagged arm also kills the response.
    t = np.exp(2j * np.pi / 3)
    tag = np.diag(
        [t ** ((k == 2) - (i == 2)) for i, _, k in product(range(3), repeat=3)]
    )
    detector = tag.conj().T @ v @ tag
    np.testing.assert_allclose(np.trace(detector @ drive), 0, atol=2e-15, rtol=0)
    # One sine tangent of the full release misses w but changes the class slope.
    n = s.sources.n
    imag = n.sweep()[1]
    for (i, j, h), observed in [("GHI", 84), ("BFA", 136)]:
        x, y, z = n.swap(i + j), n.swap(i + h), n.swap(j + h)
        assert np.trace(imag @ (x + y + z)) == observed
        assert np.trace(imag @ (2 * n.EYE - x @ y - y @ x)) == 0
