"""Finite tolerances for FOUR_CYCLES.md. Run python3 -IBS four_cycles.py."""

from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("local_past.py")))
PI_HI = Q(355, 113)


def cosine_lower(x):
    assert 0 < x < 3
    return sum((-1) ** j * x ** (2 * j) / factorial(2 * j) for j in range(12))


def upper(x):
    scale = 10**10
    return Q(isqrt(x.numerator * scale**2 // x.denominator) + 1, scale)


def threshold(e, tail, floor):
    delta = (2 * upper(e * (1 - e)) + tail) / (1 - tail)
    assert delta < Q(22, 1000)
    # cos(1.54)>0.022, so every gap is above 1.54.
    low = Q(154, 100)
    assert cosine_lower(low) > delta
    h = 2 * delta / (1 - delta) * (9 * PI_HI / 4 - low)
    b = 2 * h / 3
    d1 = delta + (2 * h * h + b * b) / 6
    d2 = delta + b / 2 + h * h / 2
    root = upper(Q(2))
    base = 1 - root * d1 - d2 / 2
    assert base > 0
    loss = (delta + d1 + root * d2) / (4 * base)
    # T <= floor times pi would make the two bounds on cos(T/3) incompatible.
    assert cosine_lower(floor * PI_HI / 3) > loss - 1 / root


def check():
    P["check"]()
    for n in (100, 1000, 10000):
        floor = {100: "2.158", 1000: "2.243", 10000: "2.249"}[n]
        threshold(Q(1, n * n), Q(1, 10 * n), Q(floor))
    # Clock control, weights 1/4 on energies 0,1/4,1/2,3/4.
    assert 3 * Q(3, 4) == Q(9, 4) and 3 * Q(1, 2) == Q(3, 2)
    assert 2 * Q(1, 2) * Q(2158, 1000) == Q(1079, 500)
    print("Four-cycle comparisons and three field thresholds pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
