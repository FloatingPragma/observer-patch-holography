"""Exact checks for the matched-chord reduction and two-sign ambiguity."""

from fractions import Fraction as Q

gamma = Q(5, 4)
delta = gamma - 1
t = delta / (gamma + 1)
EF, ER = Q(100), Q(207, 2)


def point(n):
    x, y = -2 * n + Q(1, n), -n + Q(2, n)
    assert x**2 + y**2 - 2 * gamma * x * y == Q(9, 2)
    assert x < y < 0
    return x, y


def uv(pair):
    x, y = pair
    return x + y, y - x


def match():
    forward = [point(n) for n in (8, 7, 6)]
    reverse = [(x - 1, y + 2) for x, y in forward[:2]]
    shifts = {
        (r - x, s - y) for (r, s), (x, y) in zip(reverse, forward[:2], strict=True)
    }
    assert shifts == {(-1, 2)}
    (u1, v1), (u2, v2), (u3, v3) = map(uv, forward)
    assert u1 < u2 < u3
    s = (u2 - u1) / 2
    a = (v1 - v2) / (2 * s)
    c = (v2 - v3) / (u3 - u2)
    assert 0 < c < a and a * a < t
    slope = (u3 - u1) / (2 * (a - c))
    j = (v1 - uv(reverse[0])[1] - EF + ER) / 2
    y = ((u3 - u1) * t / 2 - c * (v1 - v3) / 2) / (a - c)
    # t(r-u_mid1) = a Y, t(r-u_mid2) = c (Y-(v1-v3)/2).
    x = a * y / t
    assert x > s and y > 0
    assert (t - a * a) * (y * y / t - s * s) == j * j * (1 - t) ** 2 / t**2 == 4
    assert x * x - s * s + 2 * (t - a * a) * y * slope / t > 0
    q, r = (v1 + v2) / 2 - y, (u1 + u2) / 2 + x
    assert q == r == 0 and j == Q(1, 4)
    assert (EF - q + ER - 3) / 2 == Q(401, 4)
    print("Matched five: gamma 5/4, h 1, L 401/4, waits 1 and 2")


def two_signs():
    # All expressions involving V = sqrt(radicand) below are linear,
    # except the conic identity checked using V^2 directly.
    reverse_x, reverse_y = Q(-10), Q(-2)
    slopes_squared = set()
    for h, k, low, high in ((1, 5, 13, 14), (-1, 4, 10, 11)):
        z = (gamma + 1) * h
        length = EF + delta * h
        transverse2 = length**2 - z**2
        assert transverse2 > 0 and 2 * z * z / (gamma + 1) == Q(9, 2)
        b2 = 2 * delta / transverse2
        slopes_squared.add(b2)
        assert b2 < Q(1, 100**2)
        radicand = 9 * (k * k - 4)
        assert low * low < radicand < high * high
        assert k * k == 4 * h * h + t * radicand
        for v in (low, high):
            X, Y = Q(-v - k, 2), Q(-v + k, 2)
            cr, dr = reverse_x - X, reverse_y - Y
            wait_f, wait_r = -cr, dr
            assert wait_f >= 0 and wait_r > 0
            offset = cr - delta * h
            assert length + offset + wait_f == EF
            assert length - offset + wait_r == ER
            assert dr - cr == 8 - k
            assert -20 < X - h < Y + h < Y + h + wait_r < 0
            for n in (9, 8, 7, 6):
                x, y = point(n)
                assert -20 < x + h < y - h <= y - h + wait_f < 0
    assert len(slopes_squared) == 2
    print(
        "Four forward, one reverse: same readings, distinct b^2", sorted(slopes_squared)
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    match()
    two_signs()
