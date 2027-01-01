"""Two passive counts on a single directed pair identify the unlabelled arms."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
helper = run_path(str(HERE / "read.py"))
S = 14_000_000


@lru_cache(None)
def error(n):
    if n == 0:
        return F(0)
    return F(2, 3) + max(error(i) + error(n - 1 - i) for i in range(n)) / 2


@lru_cache(None)
def trees(n, marked):
    """Shape, return to the input per unit, return from the mark per unit."""
    if n == 0:
        return [] if marked else [(".", F(0), F(0))]
    shapes = {}
    for i in range(n):
        for root, left, right in (
            ((1, 0, 0), (0, 1, 0), (0, 0, 1)) if marked else ((0, 0, 0),)
        ):
            for a, r, g in trees(i, left):
                for b, t, h in trees(n - 1 - i, right):
                    name = ("*" if root else "") + "(" + "".join(sorted([a, b])) + ")"
                    x = 1 / (3 - r - t)
                    shapes[name] = (x, x * (root + g + h))
    return [(shape, r, g) for shape, (r, g) in shapes.items()]


def infer(d, u):
    # d > u locates the sole source on the 35 side.
    assert d > u

    def fits(n, on_source):
        incoming, outgoing = (u, d) if on_source else (d, u)
        for name, r, g in trees(n, on_source):
            if abs(outgoing - r * incoming - g * S) <= error(n):
                yield n, name, r, g

    assert not any(x for n in range(1, 7) for x in fits(n, True))
    # At least seven sites are on the 35 side. At most ten remain.
    [(k, small, t, zero)] = [x for n in range(1, 11) for x in fits(n, False)]
    assert sorted(abs(u - r * d) for i in range(1, 11) for _, r, _ in trees(i, False))[
        :2
    ] == [F(195, 1049), F(183, 67)]
    assert not list(fits(8, True))
    [(size, shape, rate, _)] = list(fits(11, False))
    assert (
        size == 11
        and shape == "(((((((..).).)(..)).)((..).))(..))"
        and rate == F(2199, 4880)
    )
    assert k == 10 and t == F(7563, 16784) and zero == 0
    assert small == "((((((..).)(..)).)((..).))(..))"
    [(j, large, r, g)] = list(fits(7, True))
    assert j == 7 and r == F(144, 329) and g == F(1, 329)
    assert large == "(((((*(..).).).).)(..))"
    print("Source arm", large, r, g, "passive arm", small, t)
    # Name the shorter branch at 38 as 37 and at 33 as 0.
    leaf = F(1, 3)
    arm = helper["arm"]
    return {35: r, 37: leaf, 0: arm(leaf), 96: arm(arm(leaf, arm(leaf)))}


def control(initial, target):
    # A competing 18-worker tree. This tests the size hypothesis on tree counts.
    doors = {**helper["D"], 1: (500, 136, 64), 500: (136, 136, 1)}
    first = {**initial, 33: 0, 0: 1, 7: 0, 96: 0, 129: 0, 64: 0, 1: 0, 500: 0, 134: 0}
    calls = Counter()
    for _ in range(100):
        # Run complete parallel rounds, releasing the currently accumulated surplus.
        sent = Counter()
        totals = Counter({58: S})
        for u, row in doors.items():
            for i, v in enumerate(row):
                n = calls[u] // 3 + int((i - first[u]) % 3 < calls[u] % 3)
                totals[v] += n
                sent[u, v] += n
        if totals == calls:
            break
        calls = totals
    else:
        raise AssertionError("failed to settle")
    assert calls[136] == S
    assert tuple((sent[v, 38], sent[38, v]) for v in doors[38]) == target
    arm = helper["arm"]
    leaf = F(1, 3)
    assert arm(arm(leaf, arm(arm(leaf)))) != F(55, 141)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert error(10) == F(9, 4)
    for words, peers, first, purchases in helper["captures"]():
        w = words[38]

        def pair(v):
            return w.count(3 + peers[38].index(v)), w.count(helper["D"][38].index(v))

        d, u = pair(35)
        assert (d, u) == (53008, 23886)
        r = infer(d, u)
        assert r == helper["bought"](words, peers, first, purchases)
        assert helper["arm"](r[0], r[96]) == F(1128, 2521)
        control(first, tuple(pair(v) for v in helper["D"][38]))
