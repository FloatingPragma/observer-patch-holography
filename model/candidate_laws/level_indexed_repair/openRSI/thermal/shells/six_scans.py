"""Six unread-clock contrasts from a pair of launch weights. See SIX_SCANS.md."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "wide.py"))
T = W["T"]
PRICE = run_path(str(HERE / "mark_prices.py"))
ROOT = (F(3, 2), F(1), F(2, 3))
LINEAR = tuple(v * v for v in ROOT)


def counts():
    old = T["READ"](HERE / "tangent.json.gz", T["DIGEST"])
    new = T["READ"](HERE / "wide.json.gz", W["DIGEST"])
    assert len(old) == len(new) == 2
    for rev, ((k, *xs), (other, *ys)) in enumerate(zip(old, new, strict=True)):
        assert k == other == [bool(rev), 0, 0, 0, 113, 118]
        for x, q in zip((1040, 520, 0), LINEAR, strict=True):
            y = 260 + x // 2
            for wide, src, label in (
                (False, xs[T["GRANTS"].index(x)], [3, x, 10, 1040 - x]),
                (True, ys[list(W["FORECAST"]).index(y)], [8, y, 23, 1040 - y]),
            ):
                grants, start, *laps = src
                assert grants == label and start == [121, 122] and len(laps) == 104
                pair = tuple(sum(len(raw[i]) for _, raw in laps) for i in (0, 1))
                assert all(W["single"](laps, rev, u) == (pair, wide) for u in (3, 10))
                assert pair == tuple(
                    (1 + wide) * v for v in (9984 + 12 * x, 22464 - 12 * x)
                )
                assert F(*pair) == q
                L, R = (v // 104 for v in pair)
                assert all(tuple(map(len, raw)) == (L, R) for _, raw in laps)
                f, g = [
                    [0] + [k - start[1 - i] for _, raw in laps for k in raw[i]]
                    for i in (0, 1)
                ]
                assert PRICE["control"](f, g, L, R, 20, 104) is None
    print("Both funding lines and priorities, 12 matched endpoint comparisons.")


def weight(x):
    a, b, c = x
    return (b - c) / (a - c)


def fold(x):
    return min(x % 1, -x % 1)


def targets(phases, p, q):
    """Principal phase of b(T). Input order a0,b0,c0,aT,cT. Units of turns."""
    for signs in product((-1, 1), repeat=4):
        a, b, c, A, C = (x * y for x, y in zip(phases, (1, *signs), strict=True))
        d = p * (A - a) + (q - p) * (C - c)
        for winding in range(q):
            yield fold(b + (d + winding) / q)


def check():
    counts()
    anchors = (0, 0, 0, F(1, 4), 0)
    # Apply the proposed receipt and advance prices on the three count ratios.
    price = [(20 * v + 19) / (19 * v + 20) for v in LINEAR]
    assert price == [F(256, 251), F(1), F(251, 256)]
    assert weight(price) == F(251, 507)
    assert weight([v * v for v in price]) == F(251**2, 251**2 + 256**2)
    third = set(targets(anchors, 251, 507))
    assert third == {F(j, 2028) for j in range(1, 1014, 2)}
    answers = []
    for x, p, q, u in ((ROOT, 2, 5, F(4, 13)), (LINEAR, 4, 13, F(16, 97))):
        assert weight(x) == F(p, q)
        assert weight([v * v for v in x]) == u
        assert weight([1 / (v * v) for v in x]) == 1 - u
        allowed = set(targets(anchors, p, q))
        answers.append(allowed)
        # Positive slopes going from c to a. For the first a-c winding
        # choose 1/4 turn then increment one turn at a time.
        possible = set()
        for j in range(q):
            slope = (F(1, 4) + j) / (x[0] - x[2])
            changes = [(v - x[2]) * slope for v in x]
            assert fold(changes[0]) == F(1, 4) and changes[2] == 0
            possible.add(fold(changes[1]))
        assert possible == allowed
    root, linear = answers
    assert root == {F(j, 10) for j in (1, 3, 5)}
    assert linear == {F(j, 13) for j in range(7)}
    assert third.isdisjoint(root | linear)
    assert min(abs(a - b) for a in third for b in root | linear) == F(1, 10140)
    assert min(abs(a - b) for a in root for b in linear) == F(1, 130)
    assert 6 * F(1, 780) == F(1, 130)
    assert 4 * 5 * F(1, 40) == 4 * 13 * F(1, 104) == F(1, 2)
    print("Root:", sorted(root), "linear:", sorted(linear))
    # Direct exclusion of either one at the two extreme readouts.
    for b, p, q in [(0, 2, 5), (F(1, 2), 4, 13)]:
        assert all(fold(q * b - s * p * F(1, 4)) == F(1, 2) for s in (-1, 1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
