"""Check degree bounds and sharp calibration tolerances for three dates at 233."""

from fractions import Fraction as F
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE / "check.py"))
C = F(3, 5)


def compare(x, y):
    m = x.denominator * y.denominator
    h = abs(x - y) * m
    w = (x + y) * m
    assert h.denominator == w.denominator == 1 and gcd(int(h), m) == 1
    return m, int(h), int(w)


def roots(m, h, t):
    return {((k + sign * h * t) / m) % 1 for k in range(m) for sign in (1, -1)}


def collision_search(pairs):
    exceptional = set()
    for m, h, _ in pairs:
        exceptional.update(F(j, 2 * h) for j in range(2 * h))
    for (m, h, _), (n, k, _) in combinations(pairs, 2):
        for sign in (-1, 1):
            a = abs(h * n + sign * k * m) // gcd(m, n)
            assert a > 0
            exceptional.update(F(j, a) for j in range(a))
    degrees = {}
    for t in exceptional:
        full = set().union(*(roots(m, h, t) for m, h, _ in pairs))
        if 0 not in full:
            degrees[t] = len(full)
    return min(degrees.values()), sorted(
        t for t, n in degrees.items() if n == min(degrees.values())
    )


def construction(pairs, t, target):
    forced = set()
    degree = 0
    for m, h, _ in pairs:
        phase = h * t % 1
        # 1+z^m or a real quadratic in z^m with nonnegative coefficients.
        assert F(1, 4) <= phase <= F(3, 4)
        degree += m if phase == F(1, 2) else 2 * m
        forced.update(roots(m, h, t))
    assert degree == len(forced) == target and 0 not in forced


def tolerance(pairs, t):
    return min(PAIR["dist"](h * t) / w for _, h, w in pairs)


def optima(pairs):
    # On each affine interval of this lower envelope the maximum
    # occurs at a crossing or an endpoint.
    lines = [(F(h, w), F(-k, w)) for _, h, w in pairs for k in range(h + 1)]
    lines += [(-s, -b) for s, b in lines]
    knots = {F(0), F(1)}
    for (s, b), (u, c) in combinations(lines, 2):
        if s != u and 0 < (t := (c - b) / (s - u)) < 1:
            knots.add(t)
    best = max(tolerance(pairs, t) for t in knots)
    return best, sorted(t for t in knots if tolerance(pairs, t) == best)


def fraction_error(limit, x, y, t):
    # Exact distance from each possible 3/5 phase to the two older sets.
    return min(
        PAIR["dist"](C * (t + i) - f * (t + j)) / (i + t)
        for i in range(limit + 1)
        for j in range(limit + 1)
        for f in (x, y)
    )


def minimum_phases(pairs):
    # All solutions at the 291 lower bound must use exactly the forced roots.
    degree, possible = collision_search(pairs)
    assert degree == 291
    # At a 91 collapse the two real quadratics and one binomial have distinct
    # sums of exponents, so a negative coefficient cannot cancel.
    assert (
        len(
            {
                i * 35 + j * 65 + k * 91
                for i in range(3)
                for j in range(3)
                for k in range(2)
            }
        )
        == 18
    )
    for t in possible:
        assert 9 * t % 1 == F(1, 2)
    return [
        t for t in possible if all(F(1, 4) <= h * t % 1 <= F(3, 4) for m, h, w in pairs)
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    x, y = PAIR["forecasts"]()
    pairs = [compare(C, x), compare(C, y), compare(x, y)]
    assert pairs == [(35, 4, 46), (65, 1, 79), (91, 9, 121)]
    two = pairs[:2]
    assert tolerance(pairs, F(1, 18)) == F(1, 1422)
    assert optima(pairs) == (F(1, 242), [F(7, 18), F(11, 18)])
    assert optima(two) == (F(1, 181), [F(79, 181), F(102, 181)])
    assert collision_search(pairs)[0] == 291 and collision_search(two)[0] == 165
    construction(pairs, F(7, 18), 291)
    construction(two, F(3, 8), 165)
    construction(two, F(79, 181), 200)
    assert [m for m in range(6) if m * C % 1 == 0 and m * x % 1 and m * y % 1] == [5]
    assert minimum_phases(pairs) == [F(7, 18), F(11, 18)]
    assert [fraction_error(k, x, y, F(7, 18)) for k in (0, 12, 90)] == [
        F(1, 65),
        F(7, 12155),
        F(7, 105755),
    ]
    print(
        "Isolate 3/5: five uses for advantage, 165 for certainty, radius <1/181 for advantage"
    )
    print("All pairs: 291 uses for certainty, supremal tolerance 1/242")
