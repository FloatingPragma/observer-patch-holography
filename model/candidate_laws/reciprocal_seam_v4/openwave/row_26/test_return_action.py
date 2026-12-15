"""Check the integer rows used by Lean and the ordinary held prediction."""

import numpy as np
import sympy as sp

from . import return_action as a
from . import return_modes as r


def test_two_predictions():
    signals, decoder = a.derive()
    assert list(a.integers(signals)) == [
        [1, 1, 0, 0, 0, 0, 0, 0],
        [8, 5, 1, 0, 0, 0, 0, 0],
        [80, 37, 11, -6, 0, 0, 0, 0],
        [320, 113, 68, -42, 21, 0, 0, 0],
        [1280, 431, 297, -69, 90, 27, 0, 0],
        [20480, 7445, 4053, 1010, 813, -1098, 396, -75],
        [30720, 8813, 7959, -818, 33, -666, -180, 219],
        [81920, 26361, 12609, -1046, 1341, -2322, 288, 273],
        [61440, 4453, -2367, 410, -1491, -378, 612, -471],
    ]
    assert list(a.integers(decoder)) == [
        [1822464, 1106611, -2485925, 976780, -598191, 569912, 698208, 1210608],
        [21696, -18592, 36961, 9478, 5850, -15376, 4864, -20832],
    ]
    assert r.scale(decoder[:1, :]) < sp.Rational(359, 100)
    assert r.scale(decoder[1:, :]) < sp.Rational(431, 100)
    for k in [0, 2, 3]:
        assert r.matrix("one")[:6, :].col_join(a.controlled(k)).rank() == 7
    for j in (1, 5):
        assert a.controlled(0, j) == r.readings()["B4"]


def test_blind_pair_and_variation():
    first, second = r.arms("B")
    d = first / sum(first) - second / sum(second)
    assert r.matrix("one")[:6, :] * d == sp.zeros(6, 1)
    assert (a.controlled(0) * d)[0] == sp.Rational(113, 8398848)
    assert (a.controlled(2) * d)[0] == -sp.Rational(13, 1049856)
    assert (a.controlled(3) * d)[0] == sp.Rational(3, 2799616)
    assert (-a.response()[1] * d)[0] == -sp.Rational(217, 16797696)


def test_angle_away_from_the_calibration():
    # Propagate the two-projector comparison at a new continuous exposure.
    # This checks the action extension on the probe with weight 4,1,1.
    from . import joint_regions as joint

    angle = 0.93
    probabilities = np.prod((r.TYPES[3] / 6)[r.FIVE], axis=1)
    answer = 0
    for v, w in joint.rays():
        # Conditional preparation on the other five slots.
        U = np.moveaxis(
            np.multiply.outer(v, np.eye(243)).reshape((3,) * 6 + (243,)), 0, 2
        )
        for j in range(1, 6):
            for e in range((j + 1) % 2, 5, 2):
                z = np.exp(-1j * (angle if (j, e) == (3, 2) else np.pi / 2))
                U = ((1 + z) * U + (1 - z) * U.swapaxes(e, e + 1)) / 2
        amps = np.tensordot(v.conj(), U, axes=(0, 2)).reshape(243, 243)
        first = np.dot(abs(v) ** 2, r.TYPES[3] / 6)
        answer += 3 * w * first * np.dot(np.sum(abs(amps) ** 2, axis=0), probabilities)
    base, cosine, sine = [float(x[3]) for x in a.response()]
    assert abs(answer - (base + np.cos(angle) * cosine + np.sin(angle) * sine)) < 1e-13
