"""Sharp hidden-history bounds on rational control data. Run python3 -IBS sharp.py."""

from fractions import Fraction as F
from itertools import product


def total(w, values):
    return sum(a * b for a, b in zip(w, values, strict=True))


def masses(w, r, s, delta=0, *, mean=False):
    """Extremal successes on any group of mass s. Delta bounds input TV."""
    assert sum(w) == 1 and min(w) > 0 and 0 <= s <= 1 and 0 <= delta <= 1
    assert all(0 <= y <= 1 for y in r)
    lo = total(w, (max(0, s + y - 1) for y in r))
    hi = total(w, (min(s, y) for y in r))
    avg = total(w, r)
    tau = F(delta, 2) if mean else delta * min(s, 1 - s)
    return max(0, s + avg - 1, lo - tau), min(s, avg, hi + tau)


def hinges(x, r):
    return sorted({0, x} | {s for y in r for s in (1 - y, x - y) if 0 < s < x})


def absolute(w, lo, hi, x, q):
    """Maximum E[X |rho-q|] for independent input and a box of return rates."""
    assert 0 <= x <= 1 and 0 <= q <= 1
    assert all(0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True))

    def signed(s):
        r = tuple(min(b, max(a, x - s)) for a, b in zip(lo, hi, strict=True))
        return q * (2 * s - x) + masses(w, r, x - s)[1] - masses(w, r, s)[0]

    return max(signed(s) for s in hinges(x, (*lo, *hi)))


def last(points, gap):
    """Last nonnegative point of a concave piecewise linear gap starting at 0."""
    a = ga = 0
    for b in points:
        gb = gap(b)
        if gb < 0:
            return a + F((b - a) * ga, ga - gb)
        a, ga = b, gb
    return a


def tails(w, r, x, q, eps):
    """Worst mass with |rho-q| >= eps and a stochastic witness on three groups."""
    assert 0 <= x <= 1 and 0 <= q <= 1 and eps > 0
    return box_tail(w, r, r, x, q, eps)


def box_tail(w, lo, hi, x, q, eps):
    """Simultaneous witness in a box of allowed return rates."""
    assert 0 <= x <= 1 and 0 <= q <= 1 and eps > 0
    assert all(0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True))
    points = hinges(x, (*lo, *(1 - y for y in hi)))
    s = last(points, lambda u: (q - eps) * u - masses(w, lo, u)[0])
    t = min(x - s, last(points, lambda u: masses(w, hi, u)[1] - (q + eps) * u))
    r = tuple(min(b, max(a, t)) for a, b in zip(lo, hi, strict=True))
    assert masses(w, r, s)[0] == masses(w, lo, s)[0]
    assert masses(w, r, t)[1] == masses(w, hi, t)[1]
    low = tuple(max(0, s + y - 1) for y in r)
    high = tuple(min(t, y) for y in r)
    assert total(w, low) <= (q - eps) * s and total(w, high) >= (q + eps) * t
    for y, a, b in zip(r, low, high, strict=True):
        assert 0 <= a <= s and 0 <= b <= t and 0 <= y - a - b <= 1 - s - t
    if s + t < x:
        assert abs(
            total(w, r) - total(w, low) - total(w, high) - q * (1 - s - t)
        ) < eps * (1 - s - t)
    return s + t


def check_atoms():
    """All two-bit deterministic responses on four equal histories, X a prefix."""
    grid = [F(i, 4) for i in range(5)]
    for bias in (F(1, 2), F(3, 4)):
        w = (1 - bias, bias)
        cells = {}
        for table in product(product((0, 1), repeat=2), repeat=4):
            r = tuple(F(sum(col), 4) for col in zip(*table, strict=True))
            rho = [total(w, row) for row in table]
            for k, x in enumerate(grid):
                j = sum(rho[:k], F(0)) / 4
                dev = sum((abs(v - bias) for v in rho[:k]), F(0)) / 4
                cells.setdefault((r, x), []).append((j, dev))
        for (r, x), data in cells.items():
            js, ds = zip(*data, strict=True)
            assert masses(w, r, x) == (min(js), max(js))
            assert absolute(w, r, r, x, bias) == max(ds)
            for eps in grid[1:]:
                assert 0 <= tails(w, r, x, bias, eps) <= x
        boxes = [(a, b) for a, b in product(grid, repeat=2) if a <= b]
        for x, box in product(grid, product(boxes, repeat=2)):
            lo, hi = zip(*box, strict=True)
            assert 0 <= box_tail(w, lo, hi, x, bias, F(1, 4)) <= x
            assert absolute(w, lo, hi, x, bias) == max(
                d
                for (r, size), data in cells.items()
                if size == x
                and all(a <= y <= b for (a, b), y in zip(box, r, strict=True))
                for _, d in data
            )


def examples():
    fair = (F(1, 2),) * 2
    x = q = F(1, 2)
    assert masses(fair, (0, 1), x) == (F(1, 4),) * 2
    for mean in (False, True):
        assert masses(fair, (0, 1), x, F(1, 100), mean=mean) == (F(49, 200), F(51, 200))
    assert masses(fair, (0, 1), F(1, 100), F(1, 100), mean=True)[0] == 0
    assert absolute(fair, (0, 1), (0, 1), x, q) == 0
    assert absolute((1,), (q,), (q,), x, q) == F(1, 4)
    assert tails(fair, (F(1, 100), F(99, 100)), x, q, F(1, 10)) == F(1, 10)
    w, r = (F(1, 4), F(3, 4)), (F(3, 5), F(4, 5))
    x = q = w[1]
    assert masses(w, r, x) == (F(1, 2), F(57, 80))
    assert absolute(w, r, r, x, q) == F(23, 80)
    assert tails(w, r, x, q, F(1, 2)) == F(3, 10)
    assert box_tail(
        w, (F(59, 100), F(79, 100)), (F(61, 100), F(81, 100)), x, q, F(1, 2)
    ) == F(63, 200)
    assert absolute(w, (F(59, 100), F(79, 100)), (F(61, 100), F(81, 100)), x, q) == F(
        117, 400
    )
    print("W with independent input: J = 1/4, absolute error = 0")
    print(
        "Three edges: J in [1/2, 57/80], max absolute error = 23/80, max tail mass = 3/10"
    )


if __name__ == "__main__":
    check_atoms()
    examples()
