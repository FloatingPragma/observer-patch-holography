"""Signed energy changes for a local reference evolution. See DELAYED_TURN.md."""

from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "interval_action.py"))


def root_upper(x):
    scale = 10**14
    y = Q(isqrt(x.numerator * scale**2 // x.denominator) + 1, scale)
    assert (y - Q(1, scale)) ** 2 <= x < y * y
    return y


def bound(e, fraction, x):
    # The first omitted terms enclose the alternating tails at these x.
    assert Q(5, 2) <= x <= Q(31, 10)

    def series(offset, m):
        return sum(
            (-1) ** i * x ** (2 * i + offset) / factorial(2 * i + offset)
            for i in range(m)
        )

    sl, su = series(1, 14), series(1, 15)
    cl, cu = series(0, 14), series(0, 15)
    assert sl > 0 > cu
    lo = (sl - x * cu) / (1 - cl)
    hi = (su - x * cl) / (1 - cu)
    # x cot(x/2)-1
    dl = x * sl / (1 - cl) - 1
    du = x * su / (1 - cu) - 1
    assert -1 <= dl < du < 0
    q = e + fraction * (1 - 2 * e)
    overlap = root_upper(e * q) + root_upper((1 - e) * (1 - q))
    return (lo - root_upper(hi * hi + dl * dl) * overlap) / Q(22, 7)


def check():
    # Every consecutive update in each stated interval reverses sign.
    A["P"]["check"](A["enclosures"])
    assert [p[-2][-1] - p[-2][0] for p in A["TESTS"]] == [13, 18, 19, 23]

    # Exact normalized frequencies under a constant drive. At t=0 the
    # Bloch vector is +z, at t=pi/2 it is -z. Test both signs of the turn.
    # For B=-sqrt(3) Z, after pulling the destination projector back by A,
    # the normalized integrand is 3/4 (1-cos(4t)) sin(2t).
    def sine(n):
        # integral sin(2nt) dt between 0 and pi/2
        return Q(1 - (-1) ** abs(n), 2 * n) if n else Q(0)

    assert sine(1) == 1
    assert Q(3, 4) * (sine(1) - (sine(3) + sine(-1)) / 2) == 1

    # Quarter-turn identity on rational Bloch data. A scalar offset cancels.
    def dot(u, v):
        return sum(a * b for a, b in zip(u, v, strict=True))

    def cross(u, v):
        x, y, z = u
        a, b, c = v
        return (y * c - z * b, z * a - x * c, x * b - y * a)

    for v in ((0, 0, 1), (0, 1, 0), (Q(2, 3), Q(1, 3), Q(-2, 3))):
        for n in ((0, 0, -1), (0, 1, 0), (Q(3, 5), 0, Q(4, 5))):
            assert dot(n, n) == dot(v, v) == 1

            def change(x, sign):
                return dot(
                    x,
                    [
                        sign * y + a * dot(n, v) - b
                        for a, b, y in zip(n, v, cross(n, v), strict=True)
                    ],
                )

            for x in ((1, 0, 0), (3, 4, -5), (0, 0, -1)):
                assert change(x, -1) - change(x, 1) == -2 * dot(cross(x, n), v)
    for den, percent, angle, limit in (
        (100, 75, 261, 188),
        (100, 90, 275, 270),
        (1000, 95, 289, 356),
        (10000, 99, 303, 436),
    ):
        assert bound(Q(1, den), Q(percent, 100), Q(angle, 100)) > Q(limit, 1000)
    # One long comparison per target instead of one comparison per gap.
    for k in (3, 13, 18, 19, 23):
        for penalty in (Q(0), Q(1, 200), Q(1, k)):
            correct = [Q(1) - penalty * Q(i, k) for i in range(1, k + 1)]
            assert sum(1 - q for q in correct) == penalty * Q(k + 1, 2)
    print(
        "Four contrasts, all sign intervals, delayed control and work identities pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
