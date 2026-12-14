"""Conditional inversion on two balls, or a shell with an extra premise."""

from fractions import Fraction as Q
import json
from math import isqrt, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9
ERROR = Q(1, 100000)


def excess(h):
    """Proper volume above Euclidean on [R,2R] in units 4πR³/3."""
    return quad(lambda x: 3 * x * x * (1 / sqrt(1 - h / x) - 1), 1, 2)[0]


def core(h, s):
    """Inside R use a uniform density core of radius sR, then vacuum."""
    assert 0 < h < s <= 1

    def density(x):
        loss = h * x * x / s**3 if x <= s else h / x
        return 3 * x * x * (1 / sqrt(1 - loss) - 1)

    return quad(density, 0, 1, points=[s])[0]


def forward(h, s):
    v = core(h, s)
    j = excess(h)
    return dict(
        h=round(UNIT * h),
        core_radius=round(UNIT * s),
        ball_inner=round(UNIT * ((1 + v) ** (2 / 3) - 1)),
        ball_outer=round(UNIT * ((8 + v + j) ** (2 / 3) - 4)),
        annulus=round(UNIT * ((8 + j) ** (2 / 3) - 4)),
        excess=round(UNIT * j),
    )


def bracket(h):
    """Binomial series through cubic, using 1/2 < ln(2) < 1."""
    assert 0 <= h < 1
    a = 9 * h / 4 + 9 * h * h / 8
    b = 15 * h**3 / 16
    return a + b / 2, a + b + 7 * h**4 / (1 - h)


def power(v, up):
    # (area)^(3/2) to volume, directed rounding.
    screen = 10**14
    return Q(isqrt(v**3 * screen**2 // 1) + int(up), screen)


def inverse(row, shell, flat_inner_radius=Q(1)):
    if shell:
        assert isinstance(flat_inner_radius, Q) and flat_inner_radius > 0
    inner = 0 if shell else Q(row["ball_inner"], UNIT)
    outer = Q(row["annulus" if shell else "ball_outer"], UNIT)

    def read(sign):
        if shell:
            a = flat_inner_radius**3
            b = power(5 + outer - flat_inner_radius**2 + sign * ERROR, sign > 0)
        else:
            b = power(4 + outer + sign * ERROR, sign > 0)
            a = power(1 + inner - sign * ERROR, sign < 0)
        return b - a - 7

    lo, hi = read(-1), read(1)

    # Only measured comparisons enter the rational inversion.
    def bound(index, target, up):
        left, right = 0, UNIT // 20

        def j(n):
            return bracket(Q(n, UNIT))[index]

        assert j(left) < target < j(right)
        while right - left > 1:
            mid = (left + right) // 2
            if j(mid) < target:
                left = mid
            else:
                right = mid
        return right if up else left

    return [bound(1, lo, False), bound(0, hi, True)]


def run():
    target = forward(0.01, 1)
    frozen = core(0.01, 1) + excess(0.01)

    def residual(s):
        return core(0.009, s) + excess(0.009) - frozen

    rival = forward(0.009, brentq(residual, 0.5, 1))
    assert rival["ball_outer"] == target["ball_outer"]

    def panel(row):
        return dict(
            **row,
            ball_interval=inverse(row, False),
            annulus_interval=inverse(row, True),
        )

    return dict(
        scope="illustrative static spatial surveys only",
        unit=UNIT,
        normalized_error=int(UNIT * ERROR),
        reference=panel(target),
        matched_outer=panel(rival),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
