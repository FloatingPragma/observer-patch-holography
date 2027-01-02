"""Stationary rate contrasts from the clock at 40. See ENVELOPE.md."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("pilots.py")))
Q = P["Q"]
C = [1 + 3 * i for i in range(31)]
E = [3 + 3 * i + i % 2 for i in range(31)]
A = [2 + 3 * i for i in range(31)]
B = [1] + E
ZERO = (F(0),) * 4


def advances(f):
    def changes(row):
        return [(i + 1, x) for i, x in enumerate(row) if i == 0 or x != row[i - 1]]

    assert changes(f[0]) == [(1, 0)] + list(zip(A, C, strict=True))
    assert changes(f[1]) == [(1, 0)] + list(zip(E, A, strict=True))
    assert all(B[i] <= C[i] < E[i] for i in range(31))


def test(c, e, q, floors=ZERO):
    outward, r, left, right = floors
    u, v = left + right, outward + r
    w = [y - x for x, y in zip(c, e, strict=True)]
    individual = min(w) > max(u, v)
    pair = all(
        w[i] + w[j] > u + q * v + (q - 1) * (c[j] - e[i])
        for i, j in combinations(range(31), 2)
    )
    lower = max(q * (x + outward) - y + right for x, y in zip(c, e, strict=True))
    upper = min(q * (y - r) - x - left for x, y in zip(c, e, strict=True))
    assert (individual and pair) == (individual and lower < upper)
    if individual and pair:
        return (lower + upper) / 2
    return None


def fit(marks, b, q, floors=ZERO):
    """All dates at 40 supplied. Recover both sets of dates at 19."""
    c = [b[i] for i in C]
    e = [b[i] for i in E]
    phase = test(c, e, q, floors)
    if phase is None:
        return False
    outward, r, left, right = floors
    a = {}
    for i, x, y in zip(A, c, e, strict=True):
        low = max(x + outward, (x + left + phase) / q)
        high = min(y - r, (y - right + phase) / q)
        assert low < high
        a[i] = (low + high) / 2
    a[1] = a[2] - 1
    for i, j in zip(A, A[1:] + [95], strict=True):
        step = (a.get(j, a[i] + 1) - a[i]) / 3
        for k in range(i + 1, min(94, j)):
            a[k] = a[i] + step * (k - i)
    for rate, offset, d, g in ((1, 0, outward, r), (q, phase, left, right)):
        times = [{i: rate * x - offset for i, x in a.items()}, b]
        for row, here, other, floor in zip(
            marks, times, times[::-1], (d, g), strict=True
        ):
            assert len(here) == 93
            for i, j in enumerate(row, 1):
                if i > 1:
                    assert here[i] > here[i - 1]
                if j:
                    assert here[i] > other[j] + floor
    return True


def extend(marks, t, q, floors=ZERO):
    knots = [F(0)]
    for x in t:
        knots.append(knots[-1] + x)
    if test(knots[:-1], knots[1:], q, floors) is None:
        return False
    for n in range(1, 128):
        b = dict(zip(B, knots, strict=True))
        for i, j in zip(B, B[1:]):
            for k in range(i + 1, j):
                b[k] = b[i] + (b[j] - b[i]) * F(k - i, (j - i) * 2**n)
        if fit(marks, b, q, floors):
            return True
    raise AssertionError("No extension found")


def profile(which, epsilon):
    def floor(i):
        return F(int(which == 2 or i % 2 == which))

    t = [floor(15) + epsilon]
    for k in range(1, 16):
        gap = max(floor(15 + k), (Q - 1) * sum(t) / 2) + epsilon
        t = [gap] + t + [gap]
    group = t if which == 2 else t[which::2]
    return t, max(group) / min(group)


def total(u, v):
    largest = max(u, v)
    w = largest
    for _ in range(15):
        w = max(w + 2 * largest, Q * w + u + Q * v)
    return w


def check():
    marks = P["histories"]()
    advances(marks)
    uniform = {i: F(i) for i in range(1, 94)}
    assert (Q - 1) * (C[-1] - E[0]) - (E[0] - C[0]) - (E[-1] - C[-1]) == 28
    assert 28 / (2 * (1 + Q)) == F(77, 13)
    limit = F(23, 22)
    assert fit(marks, uniform, limit - F(1, 10**9))
    assert not fit(marks, uniform, limit)
    assert not fit(marks, uniform, Q)
    # Test an arbitrary asymmetric floor in each direction and a tight control.
    assert fit(marks, uniform, F(101, 100), tuple(F(i, 10) for i in (1, 2, 3, 4)))
    assert not fit(marks, uniform, F(1), (1, 1, 0, 0))
    for which, target in enumerate((2605747, 1952528, 3858510)):
        t, inf = profile(which, F(0))
        assert not extend(marks, t, Q)
        t, ratio = profile(which, F(1, 10**10))
        assert F(target, 10**5) < inf < ratio < F(target + 1, 10**5)
        assert extend(marks, t, Q)
        t[0], t[14] = t[14], t[0]
        assert not extend(marks, t, Q)
    assert total(2, 0) ** 2 * Q > F(102592, 100) ** 2
    assert total(0, 2) > F(103030, 100)
    gamma = F(3, 8)
    assert gamma**2 + F(1, 6) < (1 - gamma) ** 2 * (Q * Q - 1)
    assert F(102592, 100) * gamma * P["FR"]["log_lower"](Q) > F(11932, 100)
    print("Uniform clock limit 23/22. Three sharp spreads and controls passed.")
    print("Conditional release change times duration exceeds 119.32")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
