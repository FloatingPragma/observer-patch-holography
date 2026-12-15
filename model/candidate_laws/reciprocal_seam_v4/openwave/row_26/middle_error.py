"""Sharp interior error coefficients for the two radial clock means."""

from fractions import Fraction as F
from functools import cache
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
U, W, V = F(1, 4), F(3, 8), F(1, 2)
GAMMA = F(16, 9)
SCALE = 10**12
TERMS = 40


def c(x):
    return 1 / (x * (1 - x * x))


def tau(x):
    return 10 - GAMMA * c(x)


L = 10 + c(W)


@cache
def coefficients():
    # Polynomial for sum_{k=0}^{n-1} (1-D/4)^k / 4 with denominator 4^n.
    # D=(1-r^2)(1+10r(1-r^2)).
    p = [0]
    for i in range(TERMS):
        nxt = [4**i] + [0] * (len(p) + 4)
        for j, value in enumerate(p):
            for k, a in enumerate((3, -10, 1, 20, 0, -10)):
                nxt[j + k] += value * a
        p = nxt
    return tuple(p)


@cache
def integral(a, b):
    assert U <= a < b <= V
    approx = (
        sum(F(p, j) * (b**j - a**j) for j, p in enumerate(coefficients(), 1)) / 4**TERMS
    )
    err = (b - a) * F(3, 8) ** TERMS * F(2, 5)
    return approx - err, approx + err


def fraction(part, whole):
    lo, hi = integral(*part)
    a, b = integral(*whole)
    assert 0 < a <= b and 0 < lo <= hi < a
    return lo / b, hi / a


def enclose(a, b):
    return [int((a * SCALE) // 1), int(-((-b * SCALE) // 1))]


def bounds(trim):
    assert 0 < trim < W - U
    left, right = U + trim, V - trim
    tails = [fraction((U, left), (U, W)), fraction((right, V), (W, V))]
    z = 1 / left - 1 / right
    centre = 1 / (2 * L)

    def limits(a, b):
        # a,b are the tail fractions on each side of the trimmed interval.
        inner = 1 / (a * tau(left))
        outer = 1 / (b * tau(right))
        return (
            min(-centre, centre - inner),
            max(centre, outer - centre),
            min(
                -centre,
                centre - (1 + GAMMA) * inner / (left * z),
                -centre - (1 + GAMMA) * outer / (right * z),
            ),
            max(
                centre,
                centre + (1 - left**2) / (a * z),
                -centre + (1 - right**2) / (b * z),
            ),
        )

    vals = list(zip(*(limits(*x) for x in zip(*tails, strict=True)), strict=True))
    return dict(
        radii=[str(left), str(right)],
        tail_weights=[enclose(*t) for t in tails],
        m=[enclose(min(t), max(t)) for t in vals[:2]],
        release=[enclose(min(t), max(t)) for t in vals[2:]],
    )


def report():
    return dict(
        scope="Bounds per unit difference of true clock means, with exact local signs. No observed clock data.",
        scale=SCALE,
        gain=str(L),
        trims={str(x): bounds(x) for x in (F(1, 32), F(1, 16))},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
