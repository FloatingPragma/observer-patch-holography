"""Exact order-only threshold on the spread of local receipt gaps in one grant."""

from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path

# Reader, shorter gap index, longer gap index, then one or more slots
# for a limiting assignment. Both indices start at 1 inside this grant.
# Slot j lies between the receipts at positions j and j+1 along the path.
ROWS = {
    81: (
        (108, 2, 1, 37, 41, 46),
        (108, 3, 1, 49),
        (79, 1, 2, 2),
        (110, 2, 1, 53),
        (110, 3, 1, 56),
        (52, 2, 1, 30),
        (35, 2, 3, 21, 25),
        (56, 1, 3, 7),
        (83, 2, 1, 61),
        (83, 3, 1, 62),
        (37, 2, 3, 16),
        (58, 3, 2, 67),
        (87, 1, 2, 12),
    ),
    33: (
        (52, 2, 1, 26, 27, 30),
        (52, 3, 1, 33),
        (35, 2, 1, 17, 21),
        (56, 1, 2, 3),
        (83, 2, 1, 40, 41),
        (83, 3, 1, 44),
        (37, 2, 3, 12),
        (58, 3, 2, 49),
        (87, 1, 2, 8),
    ),
    52: (
        (35, 2, 1, 16, 18),
        (35, 3, 1, 24, 26),
        (56, 1, 2, 2),
        (83, 2, 1, 33, 34),
        (83, 3, 1, 37),
        (37, 2, 3, 11),
        (58, 3, 2, 42),
        (87, 1, 2, 7),
    ),
}
LOW = {81: "6.1497273300", 33: "4.4919106196", 52: "3.8752324838"}


def inside(short, long):
    """Choose disjoint short gaps inside long, taking latest starts first."""
    used = set()
    for i in sorted(range(len(short)), key=lambda k: short[k].start, reverse=True):
        gap = short[i]
        if gap.start in long and gap.stop <= long.stop and used.isdisjoint(gap):
            used.update(gap)
            yield i
    assert used and used < set(long)  # at least one strictly positive slot left


def schedule(slots, rows, short, vector):
    """Linear assignment of slot lengths. Account for any overlap first."""
    x = [Fraction(0)] * (slots + 1)  # one-based
    for gap, length, (_, _, _, *positions) in zip(short, vector, rows, strict=True):
        rest = length - sum(x[gap.start : gap.stop])
        assert rest > 0
        for j in positions:
            assert j in gap and x[j] == 0
            x[j] = Fraction(rest, len(positions))
    return x


def spread(x, gaps):
    ratios = []
    for group in gaps.values():
        lengths = [sum(x[g.start : g.stop]) for g in group]
        assert min(lengths) > 0
        ratios.append(max(lengths) / min(lengths))
    return max(ratios)


def verify(h, path, rows):
    hits = defaultdict(list)
    for j, u in enumerate(path[1:], 1):  # launch is an issue, never a receipt
        hits[u].append(j)
    # The two enclosing comparisons in the six-receipt example.
    a, b, c = hits[35][:3]
    d, e, f = hits[56][1:4]
    assert a < d < e < b < c < f
    gaps = {
        u: [range(i, j) for i, j in pairwise(v)] for u, v in hits.items() if len(v) > 1
    }
    short = [gaps[u][s - 1] for u, s, *_ in rows]
    long = [gaps[u][t - 1] for u, _, t, *_ in rows]
    matrix = [tuple(inside(short, g)) for g in long]

    def multiply(v):
        return [sum(v[i] for i in row) for row in matrix]

    selected = set(zip(short, long, strict=True))
    low = Fraction(LOW[h])
    high = low + Fraction(1, 10**10)
    # Check every column of M^40 separately. Their positive combinations
    # include the positive eigenvector. All comparisons use rational numbers.
    for j in range(len(rows)):
        v = [int(i == j) for i in range(len(rows))]
        for _ in range(40):
            v = multiply(v)
        w = multiply(v)
        assert all(0 < low * a < b < high * a for a, b in zip(v, w, strict=True))
        x = schedule(len(path) - 2, rows, short, v)
        assert [sum(x[g.start : g.stop]) for g in short] == v
        assert [sum(x[g.start : g.stop]) for g in long] == w
        for group in gaps.values():
            if len(group) == 1:  # a single gap has no competing gap
                continue
            values = [sum(x[g.start : g.stop]) for g in group]
            assert min(values) > 0
            for i, start in enumerate(group):
                for k, end in enumerate(group):
                    if values[k] >= low * values[i]:
                        assert (start, end) in selected
        # An explicit strict rational witness just above the boundary.
        assert spread([a + 1 for a in x], gaps) < high
    return matrix


def contracted(h, a, b):
    """Carry the A slot assignments to B, merging slots across deleted visits."""
    i = a.index(18)
    assert a[i - 1 : i + 8] == [35, 18, 9, 18, 7, 16, 7, 18, 35]
    assert b == a[: i + 1] + a[i + 7 :]
    for u, s, t, *slots in ROWS[h]:
        assert u not in (18, 9, 7, 16)
        kept = {j if j < i else max(i, j - 6) for j in slots}
        yield u, s, t, *sorted(kept)


def subset(opening, path, early):
    """Test only 16, 52 and 54 on the launch from 81."""
    credits = {u: opening[u] for u in (16, 52, 54)}
    order = []
    for u in path[1:]:
        if u in credits:
            credits[u] += 1
            order.append((u, credits[u]))
    common = [
        (52, 35),
        (52, 36),
        (52, 37),
        (54, 38),
        (16, 83),
        (16, 84),
        (54, 39),
        (54, 40),
        (52, 38),
    ]
    assert order == (common if early else common[:1] + [(16, 82)] + common[1:])
    if early:
        # Strict unit-spread witness on B. Other readers are unconstrained.
        dates = {16: [22, 23], 52: [0, 10, 20, 30], 54: [21, 24, 27]}
        assert all(len({b - a for a, b in pairwise(v)}) == 1 for v in dates.values())
        t = [dates[u][n - opening[u] - 1] for u, n in order]
        assert all(a < b for a, b in pairwise(t))
    else:
        # For A and C the infimum solves x^3=x+1. A rational assignment
        # just above the root checks all three readers with strict order.
        lo, hi = Fraction("1.3247179572"), Fraction("1.3247179573")
        assert lo**3 < lo + 1 and hi**3 > hi + 1
        x = (lo + hi) / 2
        t = [-x, 0, 0, x, x, x, x + 1, x + 1, x + 1 + 1 / x, x + 1 + 1 / x]
        t = [value + Fraction(j, 10**13) for j, value in enumerate(t)]
        assert all(a < b for a, b in pairwise(t))
        dates = defaultdict(list)
        for (u, _), value in zip(order, t, strict=True):
            dates[u].append(value)
        for v in dates.values():
            gaps = [b - a for a, b in pairwise(v)]
            assert min(gaps) > 0 and max(gaps) < hi * min(gaps)


def main():
    radar = run_path(str(Path(__file__).with_name("radar.py")))
    paths, credits = {}, {}
    for label, prefix, *_, path in radar["load"]():
        paths[label] = path
        credits[label] = {
            int(u): sum(op >= 3 for op in bytes.fromhex(w)) for u, w in prefix.items()
        }
        assert (credits[label][35], credits[label][56]) == (36, 21)
        subset(credits[label], path[81], label == radar["B"])
    a, b, c = (paths[radar[k]] for k in ("A", "B", "CONTROL"))
    assert a == c and a.keys() == b.keys() == ROWS.keys()
    for h, path in a.items():
        for u, *_ in ROWS[h]:
            assert len({values[u] for values in credits.values()}) == 1
        original = verify(h, path, ROWS[h])
        assert original == verify(h, b[h], list(contracted(h, path, b[h])))
        upper = Decimal(LOW[h]) + Decimal("1e-10")
        print(f"Launch at {h} gives {LOW[h]} < common threshold < {upper}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
