"""Decode the receivers by signed time differences, without using the polynomial moment map."""

from fractions import Fraction as F

import numpy as np
from mpmath import mp

from . import rail_synthesis as a
from .rail_radial import peel
from .rail_vacuum import fit, predict


def test_all_certificates():
    assert a.make() == a.read("rail_synthesis")


def filters():
    # T_j(3(S+S^{-1})/2-2), j=0,1,2,3
    first = np.array([F(3, 2), F(-2), F(3, 2)])
    x = [np.array([F(1)]), first]
    for _ in range(2):
        x.append(2 * np.convolve(x[-1], first) - np.pad(x[-2], (2, 2)))
    return np.array([np.pad(z, (3 - j, 3 - j)) for j, z in enumerate(x)])


def test_signed_replay_and_inverse():
    _, K = a.returns()
    response = [np.zeros((9, 9), dtype=object), *[a.rational(np.array(z)) for z in K]]
    records = a.read("rail_synthesis_weights")
    for name, (w, q, _) in a.CHOICES.items():
        blocks = a.rational(np.array(records[name], dtype=object)).reshape(4, 9, 4)
        shifts = (filters().T @ blocks.reshape(4, -1)).reshape(7, 9, 4)
        signed = []
        for j in range(1, 8):
            y = np.zeros((4, 4), dtype=object)
            for i, u in enumerate(shifts):
                for k, v in enumerate(shifts):
                    d = j + k - i
                    y += np.sign(d) * (u.T @ response[abs(d)] @ v)
            signed.append(y)
        with mp.workdps(70):

            def real(x):
                return mp.mpf(int(x.numerator)) / int(x.denominator)

            Y = [
                list(map(real, z))
                for z in np.array(signed).transpose(1, 2, 0).reshape(16, 7)
            ]
            expected, _, _ = predict(
                mp.mpf(16), 16 * real(w), real(q) / 256, mp.mpf(1), mp.mpf(2), 4
            )
            for j, z in enumerate(Y):
                if j % 5:
                    assert max(map(abs, z[:6])) < mp.mpf("1e-22")
                else:
                    assert max(
                        abs(b - c)
                        for b, c in zip(z[:6], expected[int(j != 0)][:6], strict=True)
                    ) < mp.mpf("1e-22")
            assert Y[0][6] - expected[0][6] < -mp.mpf(17) / 364500
            # The stored centres are approximations, so apply the same first-lag calibration.
            for j in (0, 5):
                Y[j] = [v / Y[j][0] for v in Y[j]]
            R, m, h, dx = fit([Y[0], Y[5]], mp.mpf(1), mp.mpf("1e-18"))
            assert abs(R - 16) < 1e-15 and abs(dx - 2) < 1e-15
            assert abs(m - 16 * real(w)) < 1e-15 and abs(h - real(q) / 256) < 1e-15
            assert abs(peel(Y[0], 3)[1][0] - mp.mpf(1) / 16) < 1e-20
