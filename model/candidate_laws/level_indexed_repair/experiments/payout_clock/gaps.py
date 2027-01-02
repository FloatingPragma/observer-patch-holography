"""Predict the outer reading from local records. Check the native clock transfer."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).with_name("midway.py")))
F, I, O = M["F"], M["I"], M["O"]
paid_prefix = M["M"]["paid_prefix"]
DIGEST = "cbf6441d6e7cdcbcad3d360212be087d700a9851cefcad5fc202877506b9d9ae"
CHOICES = [(1, 0), *product((2, 3), (1, 2, 3))]
ARMS = ((4363, 4366), (4455, 4450))


def replay(key, links, opening, sink, reverse):
    """Independently recover all signed words through the archive cut."""
    x, y, e, extra = key
    (a, b), (c, d) = CHOICES[x], CHOICES[y]
    hand = opening.copy()
    hand.update({4478: 1, 4378: 2, 4361: 1, 4475: 2, 4458: 1, 4460: 0,
                 4395: 1, 4410: 0, 4406: 1, 4435: 0, 4444: (1-e) % 3,
                 4363: 3-a, 4366: (1-max(1, b)) % 3, 4455: (2-c) % 3,
                 4450: (2-max(1, d)) % 3, 4405: -extra % 3})

    def cut(books, paid):
        return len(books[O]) >= 4 and sum(w >= 3 for w in books.get(I, ())) >= 3

    return paid_prefix(links, hand, sink, {O: 2}, Counter(), reverse, cut)


def count(row, parent):
    """First receipt through first payment back, inclusive."""
    prefix = row[:row.index(-parent)+1]
    assert prefix[0] == parent and len(prefix) % 2 == 0
    assert all(v < 0 for v in prefix[1::2])
    assert prefix[2::2] == [-u for u in prefix[1:-1:2]]
    return len(prefix) // 2


def intervals(n):
    return max(0, n-1)


def predict(local):
    """No door settings, outer window, native reader placement or service dates."""
    reference = 2 + count(local[4444], 4447)
    values = []
    for u, v in ARMS:
        a = count(local[u], I)
        b = count(local[v], u) if -v in local[u][:2*a] else 0
        values.extend((a, b))
    child = count(local[4405], 4450) if -4405 in local.get(4450, [])[:2*values[3]] else 0
    score = reference - sum(map(intervals, values))
    return reference, tuple(values), child, M["sign"](score), M["sign"](score-intervals(child))


def marks(local, reports):
    """Replay the two directions of each reader pair from its own original books."""
    assert len(reports) == 3
    for (u, v), pair in zip((*ARMS, (4450, 4405)), reports, strict=True):
        parent, child = local.get(u, []), local.get(v, [])
        # The parent pays the child at most once before its own return.
        if child:
            assert parent.count(-v) == parent.count(v) == 1
            outbound = (parent.index(-v)+1) // 2
            incoming = parent.index(v) // 2
            assert outbound == incoming
            n = count(child, u)
            assert len(child) == 2*n
            expected = [outbound]*n, [0]*incoming + [n]*(len(parent)//2-incoming)
        else:
            assert -v not in parent
            expected = [], [0]*(len(parent)//2)
        # Each pair in the archive is even first, odd second.
        assert tuple(pair if v % 2 == 0 else reversed(pair)) == expected


def exclusion(panel):
    # Compare sums of actual inputs, component by component, at the same reference.
    rows = [panel[x, y, 0, 0] for x, y in ((0, 6), (6, 0), (1, 2), (2, 1))]
    assert [r[0] for r in rows] == [3]*4
    assert [r[-1] for r in rows] == [-1, -1, 0, 0]
    assert all(a+b == c+d for a, b, c, d in zip(*(r[1] for r in rows), strict=True))


def distinguish(panel):
    """Minimum independent message counts on the measured Cartesian product."""
    ys = sorted({(y, g) for _, y, _, g in panel})

    def outcome(x, yg, e):
        y, g = yg
        return panel[x, y, e, g][-1]

    xs, refs = range(7), range(3)
    assert len({tuple(outcome(x, yg, e) for yg, e in product(ys, refs)) for x in xs}) == 5
    assert len({tuple(outcome(x, yg, e) for x, e in product(xs, refs)) for yg in ys}) == 7
    assert len({tuple(outcome(x, yg, e) for x, yg in product(xs, ys)) for e in refs}) == 3
    # Same five stations (including main-pair marks), three distinct outcomes.
    assert [outcome(1, (3, g), 2) for g in range(3)] == [1, 0, -1]


def assess(rows, reverse):
    links, hand, sink, excluded, _ = F["opening"]()
    panel, original = {}, {}
    for key, raw, reports in rows:
        x, y, e, extra = key
        books = F["unpack"](raw)
        assert set(books).isdisjoint(excluded)
        assert books == replay(key, links, hand, sink, reverse)
        local = {u: M["names"](u, books[u], links)
                 for u in (4363, 4366, 4455, 4450, 4405, 4444) if u in books}
        marks(local, reports)
        R, values, n, short, full = predict(local)
        assert R == 3+e and values == CHOICES[x]+CHOICES[y]
        assert n == (extra+1 if values[3] == 3 else 0)
        # On the third registration 4450 reads this mark on its own copy.
        reported = reports[2][0][-1] if values[3] else 0
        assert reported == n
        obs = M["compare"](M["names"](O, books[O][2:4], links), 4427, 4471)
        assert obs == full and tuple(key) not in panel
        panel[tuple(key)] = R, values, n, short, obs
        original_key = x, y, e
        record = {u: row for u, row in local.items() if u != 4405}, reports[:2]
        assert original.setdefault(original_key, record) == record
    assert set(panel) == {(x, y, e, g) for x, y, e in product(range(7), range(7), range(3))
                          for g in range(3 if y in (3, 6) else 1)}
    exclusion(panel)
    distinguish(panel)
    return panel


def check():
    first, second = F["read"]("gaps", DIGEST)
    panel = assess(first, False)
    assert panel == assess(second, True)
    totals = Counter((key[3], row[-1]) for key, row in panel.items())
    assert [totals[g, s] for g in (1, 2) for s in (-1, 0, 1)] == [38, 3, 1, 41, 1, 0]
    return (Counter(row[-1] for key, row in panel.items() if not key[3]),
            Counter(key[3] for key, row in panel.items() if row[-2] != row[-1]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("First comparisons and misses without the last clock", check())
