"""Exact frequency and representation checks for the three-pair detector."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
Q = R["Q"]
CYCLE = (1, 4, 2, 7)
ENROLLED = (0, *CYCLE, "T")


def roots(splits):
    """Two steps must swap the first two splits, ignoring the final third."""
    for images in permutations(splits):
        m = dict(zip(splits, images, strict=True))
        if all(m[m[v]] % 4 == 2 * (v & 1) + ((v >> 1) & 1) for v in splits):
            yield m


def means(rows, tickets, flip):
    products = [rows[v, first, flip] for v, first in tickets]
    return tuple(F(sum(col), len(products)) for col in zip(*products, strict=True))


def check_mixture(tickets, flip):
    """Every fixed choice gives the uniform triple in an antipodal pool."""
    for sides in product(range(2), repeat=3):
        counts = Counter()
        for v, first in tickets:
            splits = Q["bits"](Q["rotate"](v) if flip else v)
            selected = tuple(
                x ^ (s & t)
                for x, s, t in zip(Q["bits"](first), sides, splits, strict=True)
            )
            counts[selected] += 1
        assert len(counts) == 8 and set(counts.values()) == {len(tickets) // 8}


def fit(row):
    # Coordinates (z, sqrt(3)x, sqrt(3)y) from the actual signed products.
    z, a, b = row[0], row[1] - row[2], row[4] - row[7]
    assert row == (
        z,
        (a - z) / 2,
        (-a - z) / 2,
        0,
        (b - z) / 2,
        z / 2,
        z / 2,
        (-b - z) / 2,
    )
    assert z * z + (a * a + b * b) / 3 == 1
    return z, a, b


def check():
    rows = R["check"]()
    assert not list(roots((1, 2, 3)))
    splits = (1, 2, 5, 6, 7)
    lifts = list(roots(splits))
    assert len(lifts) == 4
    assert [m for m in lifts if all((m[v] >> 1) & 1 == v >> 2 for v in splits)] == [
        {v: Q["rotate"](v) for v in splits}
    ]
    for v in range(8):
        rotated = Q["rotate"](v)
        for first in range(8):
            assert rows[v, first, 1] == rows[rotated, first, 0]

    table = {}
    for axis in ENROLLED:
        plus = list(Q["enroll"](axis))
        minus = list(Q["enroll"](axis, True))
        for f in (0, 1):
            check_mixture(plus + minus, f)
            pos = means(rows, plus, f)
            table[axis, f] = pos
            assert means(rows, minus, f) == tuple(-x for x in pos)
        z, a, b = fit(table[axis, 0])
        assert fit(table[axis, 1]) == (z, -b, a)
        if axis != "T":
            assert table[axis, 0][axis] == 1
            target = CYCLE[(CYCLE.index(axis) + 1) % 4] if axis else 0
            assert Counter((Q["rotate"](v), first) for v, first in plus) == Counter(
                Q["enroll"](target)
            )
    for i, j in product((0, *CYCLE), repeat=2):
        want = 1 if i == j else -F(1, 2) if 0 in (i, j) or i ^ j == 3 else F(1, 4)
        assert table[i, 0][j] == want

    # A balanced mixture of endpoints vs the rotated L preparation.
    mix = tuple((x + y) / 2 for x, y in zip(table[1, 0], table[2, 0], strict=True))
    step = table[1, 1]
    assert step == table[4, 0]
    assert [s for s in range(8) if step[s] != mix[s]] == [4, 7]
    assert (mix[4], step[4], step[7]) == (F(1, 4), 1, -F(1, 2))
    z, a, b = fit(table["T", 0])
    assert (z, a, b) == (F(1, 4), F(3, 4), F(3, 2))
    score = (z + a + 2 * b) / 4
    assert score == 1 and (4 * score - 1) ** 2 > 7

    # First two splits and old questions unchanged, third split biased.
    fixed = [(v if v == 7 else v & 3, x) for v, x in Q["enroll"](1)]
    biased = means(rows, fixed, 0)
    assert biased[:4] == table[1, 0][:4] and biased[4] == 0
    # Isolate the double split of the earlier apparatus. It is an enrolled
    # *ticket*, but allowing its antipodes separately contradicts the trines.
    isolated = [(v, x) for v, x in fixed if v == 7]
    check_mixture(isolated + [(v, x ^ 4) for v, x in isolated], 0)
    assert means(rows, isolated, 0)[:3] == (-1, 1, 1)
    # Opposite poles on one fixed Z axis and the same physical gate order.
    # Calibrate on L+, score L− with no choice of the relative angle left.
    for negative, pop in ((False, F(1, 4)), (True, F(3, 4))):
        pool = list(Q["enroll"](1, negative))
        start = means(rows, pool, 0)
        end = means(rows, pool, 1)
        assert (1 + start[0]) / 2 == (1 + end[0]) / 2 == pop
        target = -1 if negative else 1
        assert start[1] == end[4] == target
        assert (1 + target * end[1]) / 2 == F(5, 8)
        assert (1 + target * end[7]) / 2 == F(1, 4)
    # A shared elapsed-time law and opposite log odds imply a sum of 5/4
    # regardless of the average sine. Measured sum = 2.
    assert (2 - 2 * (1 + mix[4]) / 2) / 2 == F(3, 8)
    # Two L+ blocks and one Z+ block give a flat Z reference.
    balanced = 2 * list(Q["enroll"](1)) + list(Q["enroll"](0))
    for f in (0, 1):
        data = means(rows, balanced, f)
        assert data[0] == 0 and (1 + data[4]) / 2 == F(2 + f, 4)
    return score, (1 + mix[4]) / 2, (1 + step[4]) / 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
