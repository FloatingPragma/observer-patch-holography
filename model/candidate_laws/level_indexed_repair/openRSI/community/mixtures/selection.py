"""Direct joint reports and responses on every starting position of each path."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "hidden.py"))
C, R = H["C"], H["R"]
U, B, W, D, E = range(5)


def records():
    old = H["load"](
        R["HERE"] / "books.json.gz",
        "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75",
    )
    new = H["load"](
        HERE / "tour.json.gz",
        "d5714e1d669703ab1f1e608b582c980d9debdb445d01c6a409bb1db9d63a2c23",
    )
    rows = [r for r in old if len(r["sites"]) == 5]
    assert len(rows) == 24 and len(new) == 48
    for row, far, near in zip(rows, new[::2], new[1::2], strict=True):
        chart = R["contacts"](row)
        assert (far["buyer"], near["buyer"]) == (D - chart[2], chart[2])
        yield row, chart, far, near


def allowed(doors):
    for last in product(range(3), repeat=5):
        dst = [r[d] for r, d in zip(doors, last, strict=True)]
        if all(v == 5 or dst[v] != i for i, v in enumerate(dst)):
            yield last


def prior(row, chart, sample):
    sites = row["sites"]
    assert sites == sample["sites"] and row["priority"] == sample["priority"]
    _, hands, _ = C["replay"](sites, chart, row["first"], [1] * 5, 0)
    j = sample["buyer"]
    last = [(d - 1) % 3 for d in hands]
    history, _ = R["train"](chart, last, j, 144, row["trains"][int(j == D)])
    if j == chart[2]:
        assert history == history[:48] * 3 and len(set(history)) == 48
        return history[:48]
    assert set(history) == set(allowed(chart[0])) and len(set(history)) == 144
    return history


def replay(sites, chart, last, source, dose):
    # With a single buyer, the other starting lane only adds an idle half.
    funds = [int(i == source) * dose for i in range(5)]
    books, hands, _ = C["replay"](sites, chart, [(d + 1) % 3 for d in last], funds, 0)
    return list(map(bytes.fromhex, books)), tuple((v - 1) % 3 for v in hands)


def responses(row, chart, sample):
    history = prior(row, chart, sample)
    changes = {}
    for k, source, dose, raw in sample["trials"]:
        if dose != 1:
            continue
        last = history[k]
        books, new = replay(row["sites"], chart, last, source, 1)
        assert [b.hex() for b in books] == raw
        counts = tuple(sum(x < 3 for x in word) for word in books)
        assert (last, source) not in changes
        changes[last, source] = (counts, new)
    assert set(changes) == set(product(history, range(4)))
    for k, last in enumerate(history):
        assert changes[last, sample["buyer"]][1] == history[(k + 1) % len(history)]
    return history, changes


def totals(history, changes, i, j, d, e):
    a = sum(last[i] == d for last in history)
    b = sum(last[j] == e for last in history)
    both = sum(last[i] == d and last[j] == e for last in history)
    x = sum(changes[last, i][0][j] for last in history)
    y = sum(changes[last, j][0][i] for last in history)
    return a, b, both, x, y


def cycles(history, changes, buyer):
    left = set(history)
    result = []
    while left:
        v = min(left)
        cycle = []
        while v in left:
            left.remove(v)
            cycle.append(v)
            v = changes[v, buyer][1]
        assert v == cycle[0]
        result.append(cycle)
    assert [len(c) for c in result] == [48] * 3
    return result


def select(history, changes, chart):
    doors, _, near = chart
    far = D - near
    g = B if far == U else W
    cells = cycles(history, changes, near)

    # Move the weight of one position to another. Without stationarity this
    # preserves both measured comparisons while changing E's last report.
    def local(v):
        return v[far], v[g], changes[v, far][0][g], changes[v, g][0][far]

    first = history[0]
    assert any(t[E] != first[E] and local(t) == local(first) for t in history[1:])
    if (
        near == D
        and doors == [[5, 5, 1], [0, 2, 5], [3, 5, 1], [4, 2, 5], [5, 5, 3]]
        and first == (1, 2, 1, 1, 1)
    ):
        assert history[34] == (1, 2, 1, 1, 2)
        assert local(history[34]) == local(first)
    heavy = []
    for d in range(3):
        if doors[far][d] != 5:
            continue
        e = doors[g].index(5)
        counts = []
        for cell in cells:
            a, b, ab, x, y = totals(cell, changes, far, g, d, e)
            assert (b, ab, x, y) == (21, 7, 21, 21)
            counts.append(a)
        assert sorted(counts) == [18, 18, 19]
        heavy.append(counts.index(19))
        assert totals(history, changes, far, g, d, e) == (55, 63, 21, 63, 63)
    assert len(set(heavy)) == len(heavy) == 2
    # The two linear equations leave only the uniform orbit weights.
    assert F(7, 48) - F(55, 144) * F(21, 48) == -(F(21, 48) ** 2) / 9


def main():
    audit = Counter()
    for row, chart, far, near in records():
        history, changes = responses(row, chart, far)
        short, control = responses(row, chart, near)
        assert all(changes[key] == value for key, value in control.items())
        select(history, changes, chart)
        for tour in (history, short):
            n = len(tour)
            a, b, both, x, y = totals(tour, changes, U, B, *row["selected"][:2])
            cov = F(n * both - a * b, n * n)
            predicted = -F(x * y, 9 * n * n)
            assert (cov == predicted) == (n == 144)
            assert F(x, n) == F(y, n) == (F(7, 16) if chart[2] == D else F(1, 2))
            audit[chart[2], n, a, b, both, x, y, cov, predicted] += 1
    assert sum(audit.values()) == 48
    for key, count in sorted(audit.items()):
        print(count, "tours, E at", "UBWD"[key[0]], *key[1:])
    print(
        "24 partitions into three cycles. The two exits single out different cycles on every chart."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
