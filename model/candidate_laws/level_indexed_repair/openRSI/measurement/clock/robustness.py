"""Exact contrast bounds on the archived live dates. No new settlements."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

TRINE = [(1, F(-1, 2), F(-1, 2)), (F(-1, 2), 1, F(-1, 2)), (F(-1, 2), F(-1, 2), 1)]
LATER = (F(1, 2), F(-3, 4), 0)
TARGET = TRINE + [LATER]
SIGNED = ((1, 1, 1, 1, 4), (-2, 1, -2, 1, -2), (1, -2, 1, -2, -2))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def receipts():
    source = run_path(str(Path(__file__).with_name("reciprocity.py")))["SRC"]
    live = run_path(str(source["HERE"] / "live" / "read.py"))
    counted = Counter()
    for f, _, pairs, pulse in live["source_words"]():
        dates = list(live["dates"](pairs))
        page = {j: v for _, j, v, _ in dates}
        for i in range(3):
            chosen = list(live["keep"](dates, i))
            if pulse is None:
                assert len(chosen) < 8
                continue
            assert len(chosen) == 8
            signed = Counter()
            later = 0
            for t, j, v in chosen:
                assert t < j + 4 <= 104
                assert all(
                    page[j + d + 1] == live["TURN"][page[j + d]] for d in range(4)
                )
                orientation = live["R"]["sign"](i & v)
                signed[v] += orientation
                later += orientation * (1 if pairs[j + 3][0] else -1)
            assert tuple(signed[v] for v in (1, 2, 5, 6, 7)) == SIGNED[i]
            assert F(later, 8) == LATER[i]
            for q in range(3):
                score = sum(n * live["R"]["sign"](q & v) for v, n in signed.items())
                assert F(score, 8) == TRINE[q][i]
        counted[f, pulse is not None] += 1
    assert counted == {
        (f, full): 128 if full else 16
        for f in (663005, 1727667)
        for full in (False, True)
    }
    print("Books by F and completion", dict(counted))


def check_columns():
    # All functions of the entire five-code trajectory.
    totals = Counter()
    for g in product((-1, 1), repeat=5):
        m = tuple(F(dot(row, g), 8) for row in SIGNED)
        assert sum(m) == 0
        norm = dot(m, m)
        totals[norm] += 1
        if norm > F(9, 8):
            assert m in TRINE or tuple(-x for x in m) in TRINE
    assert totals == {0: 2, F(3, 8): 16, F(9, 8): 8, F(3, 2): 6}


def noise():
    h = [tuple(4 * x for x in m) for m in TRINE] + [(-9, -14, -11)]
    w = (296, 461, 380, 36)
    assert all(dot(row, target) == 6 for row, target in zip(h, TARGET, strict=True))
    diagonal = (11016, 17136, 13464)
    for i, j in product(range(3), repeat=2):
        x = sum(p * row[i] * row[j] for p, row in zip(w, h, strict=True))
        assert x == (diagonal[i] if i == j else 0)
    bound = F(sum(diagonal), 36 * sum(w))
    assert bound == F(68, 69)
    for m in TARGET:
        common = F(sum(m) ** 2, 3)
        assert bound * ((dot(m, m) - common) * F(23, 34) + 23 * common) == 1
    print("Optimal squared visibility", bound)


class Interval:
    """Closed rational intervals for the strictly positive dual multipliers."""

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, x):
        x = interval(x)
        return Interval(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + -x

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = interval(x)
        points = [a * b for a, b in product((self.lo, self.hi), (x.lo, x.hi))]
        return Interval(min(points), max(points))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = interval(x)
        assert x.lo * x.hi > 0
        return self * Interval(1 / x.hi, 1 / x.lo)

    def __rtruediv__(self, x):
        return interval(x) / self

    def inside(self, lo, hi):
        return F(lo) < self.lo <= self.hi < F(hi)


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def polynomial(a):
    n = 1 - 24 * a + 128 * a * a
    m = 68 - 384 * a + 256 * a * a
    return ((3 - 4 * a) ** 2 * n + a * a * m) * (m + n) - 9 * m * n


def additive():
    lo = F(50379446717130, 10**16)
    hi = lo + F(1, 10**16)
    assert polynomial(lo) > 0 > polynomial(hi)
    a = Interval(lo, hi)
    n = 1 - 24 * a + 128 * a * a
    m = 68 - 384 * a + 256 * a * a
    assert n.lo > 0 and m.lo > 0
    eta = 3 * n / (m + n)
    lam = (3 - eta) / 2
    assert eta.inside("0.03953", "0.03954") and lam.inside("1.4802", "1.4803")
    u = (F(3, 2) - 2 * a) / lam
    t = (a / eta - u) / 3
    assert t.hi < 0 < (u + t).lo
    k = [(d + F(1, 12)) / lam + (a - F(1, 12)) / eta for d in LATER]
    assert all(h.hi < 0 for h in k)
    products = [k[(i + 1) % 3] * k[(i + 2) % 3] for i in range(3)]
    w = -sum(products) / (2 * u * t + 3 * t * t)
    weights = [((u * t + t * t) * w + p) / (u * t) for p in products]
    for val, (lower, upper) in zip(weights, ((8, 9), (14, 15), (11, 12)), strict=True):
        assert val.inside(lower, upper)
    print("Optimal maximum probability error between", lo / 2, "and", hi / 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    receipts()
    check_columns()
    noise()
    additive()
