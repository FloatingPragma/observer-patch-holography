"""Exact spectral and visibility controls for FOUR_LEVELS.md."""

from fractions import Fraction as F


def chebyshev(n):
    """Coefficients in increasing order. T_n(cos a)=cos(n a)."""
    a, b = (1,), (0, 1)
    for _ in range(n):
        a, b = (
            b,
            tuple(
                u - v
                for u, v in zip((0,) + tuple(2 * x for x in b), a + (0, 0), strict=True)
            ),
        )
    return a


def check():
    # The three pairs of observation dates are checked by contrast_switch.
    for p, q in ((20, 19), (79, 77)):
        h = 3 * (p + q)
        offsets = {F(i, p + q) for i in (p + q, p, q, p - q)}
        assert len(offsets) == 4 and min(offsets) > 0 and max(offsets) == 1
        zeros = {F(17)} | {17 + j * s for s in offsets for j in (-1, 1)}
        for side in (0, 1):
            pairs = []
            for d in (48, 51, 54):
                if side == 0:
                    pairs.append((75 * p + (91 - d) * q, (75 + d) * p + 91 * q))
                else:
                    pairs.append(((97 - d) * p + 77 * q, 97 * p + (77 + d) * q))
            assert {F(b - a, h) for a, _ in pairs for _, b in pairs} == zeros
        support = {-1, 1}
        for s in offsets:
            support = {k + j for k in support for j in (-2, 0, 2)}
            for j in (-1, 1):
                assert 2 * (17 + j * s) == 34 + j * 2 * s
        assert support == set(range(-9, 10, 2))
        assert all((34 * k) % 68 == 34 for k in support)
        for m in (16, 17, 18):
            d = 3 * m
            assert d in (48, 51, 54)
            assert (p + q) * d == m * h
            assert 78 * (p - q) * d == (2 if p == 20 else 1) * m * h
    # 2(x-c) T17 = T16 + T18 - 2c T17, independently of c.
    assert tuple(
        x + y for x, y in zip(chebyshev(16) + (0, 0), chebyshev(18), strict=True)
    ) == (0,) + tuple(2 * x for x in chebyshev(17))
    # Angle unit pi/34. Track phases at the two positive levels.
    for k, sign in ((1, 1), (3, -1)):
        assert (17 * k - 17 * sign) % 68 == 0
        assert (34 * k) % 68 == 34
        assert (16 * k - (17 * sign - k)) % 68 == 0
        assert (18 * k - (17 * sign + k)) % 68 == 0
    eta = delta = F(1, 10000)
    assert (3 * F(22, 7 * 34) + delta) ** 2 / 2 < F(1, 25)
    second = 289 * (2 * eta + 17 * delta / 25) + (17 * delta) ** 2
    assert 0 < second < F(1, 2) and (1 - 2 * second) ** 2 > F(71, 100)
    print("Minimum width times h in units of hbar: 3 pi / 17.")
    print("Sharp revival and noisy lower bound above 0.71 verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
