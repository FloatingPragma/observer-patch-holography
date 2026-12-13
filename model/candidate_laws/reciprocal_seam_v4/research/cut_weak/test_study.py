from fractions import Fraction as F
import numpy as np

from .study import G, SCALE, cameras, compare, contacts, mean, opening, switching


def test_electric_projection_and_repair():
    q = np.array([1, 1, 1, 0, -3])
    assert SCALE / F(2 * (q @ q)) == F(1, 18)
    i, ii = cameras()
    for cuts, post in ((i, F(244, 15)), (ii, F(84, 5))):
        assert opening(cuts, (0, 9)) == (0, 0, F(1, 4), F(6, 5))
        assert opening(cuts, (3, 6)) == (1, 2, F(1, 12), F(14, 15))
        assert sum(mean(s) for s in cuts.values()) == post
        assert all(mean(s) == mean(set(range(10)) - s) for s in cuts.values())


def test_motion_and_switches():
    for index, cuts in enumerate(cameras()):
        result = {
            e: (d, delta, kin0, kin1) for e, d, delta, kin0, kin1 in contacts(cuts)
        }
        assert len(result) == 9
        for d, delta, kin0, kin1 in result.values():
            assert abs(delta + kin1 - kin0) < 1e-11
        assert result[0, 1][0] == 2
        assert result[6, 7][0] == F(-2, 3)
        assert result[4, 5][0] == 0
        assert abs(result[4, 5][1] - (0, 0.6824245710765187)[index]) < 1e-11
        assert abs(result[6, 7][1] + 0.332975564428611) < 1e-11
        p, s1, s2, total, fixed = switching(cuts)
        assert abs(result[0, 1][1] - 2 * p) < 1e-11
        assert abs(s1 + 6 * G) < 1e-11
        assert abs(total + 1.3431384950478922) < 1e-11
        assert abs(fixed - 0.556929882321041) < 1e-11


def test_profile_and_electric_control():
    # Conditioning either sign of the companion gives the same B,C exchange.
    bc = np.eye(3)[[0, 2, 1]]
    low = np.array([0, 1, -1])
    old = np.array([-1, 2, -1])
    for index, cuts in enumerate(cameras()):
        for weights, counts in (
            ((0, 1, 1), ((9, 18, 0), (9, 9, 9))),
            ((1, 4, 1), ((25, 0, 2), (22, 0, 5))),
        ):
            rows = compare(cuts, weights)
            assert len(rows) == 27
            assert {m for m, _, _ in rows} == {1, 2, 3, 4}
            for m, n, p in rows:
                # n and p in this loop are electric-only readings.
                assert n < p
                gap = float(SCALE) * m * (np.eye(3) + bc)
                assert np.allclose(gap @ low, 0)
                assert abs(old @ gap @ old / 6 - 2 * m / 3) < 1e-12
            assert (
                tuple(
                    sum(np.sign(n - p + F(1, 2)) == s for _, n, p in rows)
                    for s in (-1, 0, 1)
                )
                == counts[index]
            )
            if weights == (1, 4, 1):
                assert sum(n for _, n, _ in rows) / 27 == F(10, 9)
                assert sum(p for _, _, p in rows) / 27 == (F(13, 6), F(113, 54))[index]
