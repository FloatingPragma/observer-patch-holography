"""Independent k-a-b density replay of the booked colour hand.

Each round replaces a,b by a fresh |12> and retains k. The X and Y reports
use separate copies with a common calibrated colour frame. No arm selects
an outcome of the exchange. This tests the instrument on the named path.
"""

from itertools import product
from math import cos, pi, sin, tau

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import swap_term


WORDS = list(product((1, 2), repeat=3))
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
H, N, D = 1 / 16, 32, 1 / 4
SETTINGS = (0, pi / 6, pi / 4, pi / 3, pi / 2)
ATOL = 2e-13


def exchange(edge, exposure):
    """Build the full path operator. An inverse turn uses a positive remainder."""
    swap = np.zeros((8, 8))
    for j, word in enumerate(WORDS):
        out = swap_term(*word[edge : edge + 2], flux=-2)
        assert out.flux == -2 and out.collar is None
        target = word[:edge] + (out.left, out.right) + word[edge + 2 :]
        swap[WORDS.index(target), j] = out.amplitude
    assert np.array_equal(swap, swap.T)
    assert np.array_equal(swap @ swap, np.eye(8))
    return expm(-1j * (exposure % tau) * (np.eye(8) - swap) / 2)


def hand(s, sign, dephase=None):
    prepare = exchange(1, s)
    arm = exchange(1, sign * D)
    read = exchange(0, H)
    # Nonselective colour measurements sum all projectors. Keep the
    # coherence of k when dephasing the source pair, and vice versa.
    pair_mask = np.kron(np.ones((2, 2)), np.eye(4))
    k_mask = np.kron(np.eye(2), np.ones((4, 4)))
    k = np.ones((2, 2)) / 2
    for _ in range(N):
        joint = np.kron(k, np.diag([0, 1, 0, 0]))
        joint = prepare @ joint @ prepare.conj().T
        if dephase == "before":
            joint *= pair_mask
        joint = arm @ joint @ arm.conj().T
        if dephase == "after":
            joint *= pair_mask
        joint = read @ joint @ read.conj().T
        if dephase == "hand":
            joint *= k_mask
        k = np.trace(joint.reshape(2, 4, 2, 4), axis1=1, axis2=3)
        assert abs(np.trace(k) - 1) < ATOL
        assert np.linalg.eigvalsh(k)[0] >= -ATOL
    return k


def report(k, x=X, y=Y):
    def mean(axis):
        probs = [np.trace(k @ ((np.eye(2) + t * axis) / 2)) for t in (1, -1)]
        assert all(abs(p.imag) < ATOL and -ATOL <= p.real <= 1 + ATOL for p in probs)
        assert abs(sum(probs) - 1) < ATOL
        return (probs[0] - probs[1]).real

    return mean(x) - 1j * mean(y)


def prediction(contrast):
    c, t = cos(H / 2), sin(H / 2)
    return (c * c + 1j * c * t * contrast) ** N


@pytest.mark.parametrize("s", SETTINGS)
def test_joint_exchange_and_loss_of_phase(s):
    arms = []
    for sign in (-1, 1):
        expected = prediction(cos(s + sign * D))
        measured = report(hand(s, sign))
        assert abs(measured - expected) < ATOL
        arms.append(measured)
        # Erasing coherence at s removes the odd part in the two arms.
        blank = report(hand(s, sign, "before"))
        assert abs(blank - prediction(cos(s) * cos(D))) < ATOL
        # Erasing only after conversion to populations preserves the signal.
        assert abs(report(hand(s, sign, "after")) - measured) < ATOL
        assert abs(report(hand(s, sign, "hand"))) < ATOL
    separation = abs(arms[0] - arms[1])
    assert separation < ATOL if s == 0 else separation > 0.24


def test_unknown_common_frame_preserves_gap_but_reversal_flips_sign():
    left, right = (hand(pi / 4, sign) for sign in (-1, 1))
    x, y = report(left), report(right)
    rot = np.diag([1, np.exp(0.71j)])
    for orientation in (1, -1):
        axes = (rot @ X @ rot.conj().T, orientation * rot @ Y @ rot.conj().T)
        a, b = report(left, *axes), report(right, *axes)
        assert abs(abs(a - b) - abs(x - y)) < ATOL
        signed = (a * b.conjugate()).imag
        assert abs(signed - orientation * (x * y.conjugate()).imag) < ATOL
        assert orientation * signed > 0.32
