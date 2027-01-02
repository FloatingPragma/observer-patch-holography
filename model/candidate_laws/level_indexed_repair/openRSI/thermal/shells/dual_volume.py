"""Signed controls for two cuts of the same perturbation at 19 and 40."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("pilots.py")))


def records():
    P["histories"]()
    for key, *rows in P["FR"]["read"]():
        if key[3]:
            continue
        trials = []
        for i in (3, 7):
            _, start, (words, marks), *_ = rows[i]
            trials.append((words, P["FR"]["clip"](marks, start)))
        (w, a), (v, b) = trials
        for j, pair in enumerate(((97, 94), (92, 95))):
            left, right = (P["FR"]["endpoint"](t, j) for t in (w, v))
            assert left[:264] == right[:264]
            assert a[j][:95] == b[j][:95]
            assert (a[j][95], b[j][95]) == pair
        assert [len(x) - len(y) for x, y in zip(a, b, strict=True)] == [-48, 48]
        yield Q(len(a[1]) * len(b[0]), len(a[0]) * len(b[1]))


def root(x):
    scale = 10**6
    k = isqrt(x.numerator * scale**2 // x.denominator)
    assert 0 < Q(k, scale) ** 2 <= x < Q(k + 1, scale) ** 2
    return Q(k, scale), Q(k + 1, scale)


def recover(rows):
    # Each triple is (x, entropy response, radial derivative of response).
    def coefficients(x, s, t):
        return 2 * t / x + 3 * s / x**2, x**2 * t, t + s / x

    (a, b, c), (d, e, f), (g, h, i) = [coefficients(*r) for r in rows]
    det = (a - g) * (e - h) - (b - h) * (d - g)
    assert det < -Q(4, 5)
    m = ((c - i) * (e - h) - (b - h) * (f - i)) / det
    lam = ((a - g) * (f - i) - (c - i) * (d - g)) / det
    return m, lam, i - m * g - lam * h


def trial(m, lam, sign, lapses):
    # R_19 = 1. Bound |2 eta U| from the known variation at x = 1.
    lo = hi = Q(1)
    choices = []
    j, d = [], []
    for i in range(17):
        x = 1 + Q(i, 16)
        f = 1 - 2 * m / x - lam * x**2
        if i:
            a = x - Q(1, 16)
            upper = 1 - 2 * m / x - lam * a**2
            lower = 1 - 2 * m / a - lam * x**2
            lo += a / (16 * upper * root(upper)[1])
            hi += x / (16 * lower * root(lower)[0])
        if i % 8:
            continue
        left, right = root(f)
        endpoints = []
        for s in (sign * lo * left / x, sign * hi * right / x):
            # Differentiate h times the volume change, before inversion.
            t = s * ((m / x**2 - lam * x) / f - 1 / x) + sign / f
            endpoints.append((x, s, t))
        choices.append(endpoints)
        if i != 8:
            F = lapses[i // 16]
            assert F**2 == f
            j.append(F / x)
            d.append(sign / (x * f))
    for rows in product(*choices):
        assert recover(rows) == (m, lam, sign)
    return j, d


def check():
    whole = Q(225, 121)
    assert list(records()) == [whole, whole]
    (a, b), (c, d) = trial(Q(941, 2800), Q(71, 2800), 1, (Q(11, 20), Q(3, 4)))
    (e, f), (g, h) = trial(Q(3, 16), Q(1, 16), -1, (Q(3, 4), Q(3, 4)))
    assert (b * e / (a * f)) ** 2 == c * h / (d * g) == whole
    error = Q(101, 99) ** 8
    assert P["HIGH"] ** 2 * error < Q(118, 100) < Q(158, 100) < whole / error
    print("Two priorities, first differing mark at 96. Synthetic C =", whole)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
