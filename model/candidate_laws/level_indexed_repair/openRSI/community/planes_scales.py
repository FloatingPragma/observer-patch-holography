"""Replay the many-scale planar sign model. Run with python3 -IBS planes_scales.py."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

T, U, G = F(1, 2), F(2, 5), F(5, 4)


def m(t):
    return 1 / (1 + t * t)


def length(t):
    return 2 * t * t * m(t)


def x(t):
    return 1 - length(t)


def y(t):
    return 2 * t * m(t)


def square_integral(t, b):
    """Integrate h(s,u) dL(s), b=d/u, from 0 to t."""
    if t <= b:
        return length(t)
    first = 4 * b * (t * m(t) - b * m(b))
    second = b**2 * (length(t) - length(b))
    return length(b) + first + second


def tail_integral(t, b):
    """Integrate min(1,(s/b)^2) t/s^2 ds over s >= t."""
    if t >= b:
        return F(1)
    return t * (b - t) / b**2 + t / b


def budget(d):
    c, s = x(d), y(d)
    p, q = (1 - c) / 2, (1 + c) / 2
    assert 0 < s <= F(2, 11) and c**2 + s**2 == 1
    assert d**2 == p / q and G**2 * s <= 1
    scales = []
    a = F(11, 4) * s
    while a <= T:
        scales.append(a)
        a *= 2
    w = F(6, 25) + 2 * p
    assert q * U**2 + 16 * p * len(scales) + 4 * p * U + 2 * w < q
    return c, s, p, q, scales, w


def marginal(t, d):
    c, s, p, q, scales, w = budget(d)
    assert scales[0] <= t <= T and x(t) ** 2 + y(t) ** 2 == 1
    choices = []
    for variable_first in (True, False):
        total = q * U * length(t)
        for a in scales:
            if a <= t < 2 * a:
                coin = t * m(t) / (2 * a)
                assert 0 <= coin <= 1
                total += 8 * p * coin * a / t
            if t >= (2 * a if variable_first else a):
                total += 8 * p * m(t)
        total += 2 * p * (length(t) + U * m(t))
        choices.append(total)
    total = sum(choices) / 2
    free = c * length(t) + 2 * p - total
    assert G * s * y(t) <= free <= w
    assert 1 - total - free == c * x(t)
    return total + free


def compare(t, u, d, margins):
    c, s, p, q, scales, _ = budget(d)
    joint = q * length(t) * length(u)
    weak = q * length(u) * square_integral(t, d / u)
    assert 0 <= weak <= joint
    hits = 0
    for a in scales:
        for i, j, threshold in ((t, u, a), (u, t, 2 * a)):
            if a <= i < 2 * a and j >= threshold:
                hits += 1
                mass = 8 * p * (i * m(i) / (2 * a)) * (a / i) * m(j)
                joint += mass
                weak += mass * tail_integral(i, d / j)
    assert hits == 1
    joint += 2 * p * (length(t) * m(u) + m(t) * length(u))
    assert joint == c * length(t) * length(u) + 4 * p
    assert 0 <= joint <= min(margins[t], margins[u])
    strong = q - p - margins[t] - margins[u] + joint
    assert strong == c * x(t) * x(u) and weak == s * y(t) * y(u)
    for sign in (-1, 1):
        assert abs(strong + sign * weak) <= 1


def perimeter_control(d):
    """Lower bound all one-turn costs after deleting two directions."""
    c, s, _, _, scales, _ = budget(d)
    ts = sorted(scales + [T, scales[0] * F(1001, 1000), scales[0] * F(501, 500)])
    points = [(c * x(t), s * y(t)) for t in ts]
    vertices = (
        [(c, F(0))] + points + [(F(0), s)] + [(-a, b) for a, b in reversed(points)]
    )
    n = len(vertices)
    scale = 10**35
    lower = {}
    for i, (a, b) in enumerate(vertices):
        for step in (1, 2, 3):
            j = i + step
            r, t = vertices[j % n]
            if j >= n:
                r, t = -r, -t
            squared = ((r - a) ** 2 + (t - b) ** 2) / 4
            lower[i, j % n] = isqrt(squared.numerator * scale**2 // squared.denominator)
    checks = 0
    for deleted in combinations(range(n), 2):
        kept = [i for i in range(n) if i not in deleted]
        cost = sum(lower[i, j] for i, j in zip(kept, kept[1:] + kept[:1]))
        assert cost > scale
        checks += 1
    return n, checks


def main():
    count = 0
    for d in (F(1, 11), F(1, 20), F(1, 100), F(1, 2**42)):
        c, s, _, _, scales, _ = budget(d)
        tests = sorted({T, *scales, *(a * F(3, 2) for a in scales if a * F(3, 2) <= T)})
        margins = {t: marginal(t, d) for t in tests}
        for t, u in product(tests, repeat=2):
            compare(t, u, d, margins)
            count += 1
        # A convex combination of the last ordinary, virtual and zero vectors.
        for t in (T, F(3, 5), F(4, 5), F(1)):
            a = x(t) / x(T)
            b = (y(t) - a * y(T)) / G
            assert min(a, b, 1 - a - b) >= 0
    n, checks = perimeter_control(F(1, 2**42))
    print(f"{count} ordinary pairs, {checks} deletion controls on {n} directions.")


if __name__ == "__main__":
    main()
