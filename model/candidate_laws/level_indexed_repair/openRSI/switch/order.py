"""Exact checks for ORDER.md. Run python3 -IBS order.py."""

from fractions import Fraction as F
from itertools import product

ZERO, ONE, HALF = F(0), F(1), F(1, 2)
BITS = list(product(range(2), repeat=2))
ALPHA, BETA = (0, 1), (1, 0)


def route_test():
    # First label visits Alice first. Tracing the final sign sums the X outcomes.
    # A sign projection supplies an amplitude 1/2 per order, including the source.
    def memories(s, t, copied):
        totals = {pair: ZERO for pair in BITS}
        coherence = {}
        for sign in (1, -1):
            block = {}
            for i, (p, q, target) in enumerate(((0, s, t), (t, 0, s))):
                pattern = p, q
                tag = pattern[copied] if copied is not None else None
                key = pattern, target, tag
                block[key] = block.get(key, ZERO) + HALF * sign**i
            for (pattern, target, tag), amp in block.items():
                totals[pattern] += amp**2
            coherence[sign] = sum(
                amp * block.get((BETA, target, tag), ZERO)
                for (pattern, target, tag), amp in block.items()
                if pattern == ALPHA
            )
        assert sum(totals.values()) == 1
        return totals, coherence

    for copied in (None, 0, 1):
        stats, block = memories(1, 1, copied)
        assert stats[ALPHA] == stats[BETA] == HALF
        assert not any(v for p, v in memories(1, 0, copied)[0].items() if p[0])
        assert not any(v for p, v in memories(0, 1, copied)[0].items() if p[1])
        # W=Z when the final report is the sign. Ignoring the sign erases the test.
        assert HALF + block[1] - block[-1] == (ONE if copied is None else HALF)
        assert HALF + block[1] + block[-1] == HALF


def maximize(a, b, u, v):
    lo = max(ZERO, b + v - 1), max(ZERO, a + u - 1)
    hi = min(b, u), min(a, v)
    if any(low > h for low, h in zip(lo, hi)):
        return None, "empty"
    if not a * b:
        return lo, "zero"
    lower = lo[0] / b + lo[1] / a
    upper = hi[0] / b + hi[1] / a
    if upper < 1:
        return hi, "below"
    if lower > 1:
        return lo, "above"
    t = (1 - lower) / (upper - lower) if upper > lower else ZERO
    return tuple(low + t * (h - low) for low, h in zip(lo, hi)), "line"


def square(a, b, x, y):
    # Return rational r,s representing F^2 = r + sqrt(s).
    first, second = (a - y) * x, y * (b - x)
    return first + second, 4 * first * second


def ge(left, right):
    """Compare nonnegative radicals, squaring only nonnegative quantities."""
    a, b = left
    c, d = right
    h = a - c
    if h < 0:  # sqrt(b) >= sqrt(d) + abs(h)
        t = b - d - h * h
        return t >= 0 and t * t >= 4 * h * h * d
    t = h * h + b - d
    return t >= 0 or 4 * h * h * b >= t * t


def mixture(a, b, u, v, x, y):
    # Each pure branch has the stated populations and maximal cross amplitude.
    # Compute the actual output distribution for each choice of replacement bits.
    early_a = a - y, x
    early_b = y, b - x
    wa, wb, spare = sum(early_a), sum(early_b), 1 - a - b
    assert min(*early_a, *early_b, spare) >= 0
    send_a = min(u - x, wb)
    send_b = min(v - y, wa)
    inc_u, inc_v = u - x - send_a, v - y - send_b
    assert 0 <= inc_u <= spare and 0 <= inc_v <= spare
    pa = send_a / wb if wb else ZERO
    pb = send_b / wa if wa else ZERO
    pu = inc_u / spare if spare else ZERO
    pv = inc_v / spare if spare else ZERO
    table = {}
    for s, t in BITS:
        ab, ba = ({k: ZERO for k in BITS} for _ in range(2))
        for bit in (0, 1):
            if s:
                ab[bit, 1 - bit] += early_a[bit]
            else:
                ab[bit, 1] += early_a[bit] * pb
                ab[bit, 0] += early_a[bit] * (1 - pb)
            if t:
                ba[bit, 1 - bit] += early_b[bit]
            else:
                ba[1, 1 - bit] += early_b[bit] * pa
                ba[0, 1 - bit] += early_b[bit] * (1 - pa)
        assert sum(ab.values()) == wa and sum(ba.values()) == wb
        assert ab[1, 0] + ab[1, 1] == x
        assert ba[0, 1] + ba[1, 1] == y
        out = {k: ab[k] + ba[k] for k in BITS}
        out[0, 0] += spare * (1 - pu) * (1 - pv)
        out[1, 1] += spare * pu * pv
        out[1 - t, 0] += spare * pu * (1 - pv)  # Bob first
        out[0, 1 - s] += spare * (1 - pu) * pv  # Alice first
        assert min(out.values()) >= 0 and sum(out.values()) == 1
        table[s, t] = out
    assert table[1, 1][ALPHA] == a and table[1, 1][BETA] == b
    assert table[1, 0][1, 0] + table[1, 0][1, 1] == u
    assert table[0, 1][0, 1] + table[0, 1][1, 1] == v


def grid_checks():
    grid = [F(i, 6) for i in range(7)]
    counts = {}
    for a, b, u, v in product(grid, repeat=4):
        if a + b > 1:
            continue
        optimum, case = maximize(a, b, u, v)
        counts[case] = counts.get(case, 0) + 1
        # Enumerate directly by the capacities of each order and spare mass.
        possible = []
        for x, y in product(grid, repeat=2):
            if x > b or y > a:
                continue
            first_a, first_b, rest = a - y + x, y + b - x, 1 - a - b
            if 0 <= u - x <= first_b + rest and 0 <= v - y <= first_a + rest:
                possible.append((x, y))
        assert bool(possible) == (optimum is not None)
        if not possible:
            continue
        mixture(a, b, u, v, *optimum)
        bound = square(a, b, *optimum)
        assert ge((a * b, ZERO), bound)
        if case == "line":
            assert ge(bound, (a * b, ZERO))
        for x, y in possible:
            assert ge(bound, square(a, b, x, y))
    assert set(counts) == {"zero", "below", "above", "empty", "line"}
    print("Rational population checks", counts)


def error_examples():
    # Rational parametrization of the first crossing, with kappa=1 at t=2.
    for t in range(2, 19):
        kappa = F(2 * t + 1, t * t + 1)
        err = F(1, 2 * (t * t + 1))
        assert 0 <= err <= F(1, 10)
        assert kappa + 2 - 10 * err >= 0
        assert (kappa + 2 - 10 * err) ** 2 == 4 * (1 + kappa - kappa**2)
        point, _ = maximize(HALF, HALF, err, err)
        assert point == (err, err)
        mixture(HALF, HALF, err, err, *point)
        value = square(HALF, HALF, *point)
        expected = ((kappa / 2 - err) ** 2, ZERO)
        assert ge(value, expected) and ge(expected, value)
        assert (kappa / 2 - err) ** 2 == 2 * err * (1 - 2 * err)
        if kappa == 1:
            assert err == F(1, 10)
            print("Sharp uniform error at unit contrast", err)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    route_test()
    grid_checks()
    error_examples()
