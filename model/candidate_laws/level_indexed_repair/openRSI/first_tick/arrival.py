"""When can a payment from 8 predict the next gap at 19?"""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "phase_marks/five.py"))
DISPATCH = run_path(str(F["EX"].parents[1] / "dispatch.py"))
IDS = DISPATCH["P"]["IDS"]
assert IDS == (19, 8, 21, 38, 23, 10, 3, 40)
assert DISPATCH["P"]["NEAR"][1] == (19, 21, 3)


def past(books, links, end):
    """Downward closure of 19's signed prefix, by local order and issue to receipt."""
    cut = [end] + [0] * 7
    work = [0]
    seen = [0] * 8
    while work:
        i = work.pop()
        while seen[i] < len(links[i]):
            here, source, issue = links[i][seen[i]]
            if here >= cut[i]:
                break
            seen[i] += 1
            if cut[source] <= issue:
                cut[source] = issue + 1
                work.append(source)
    prefix = tuple(b[:n] for b, n in zip(books, cut, strict=True))
    # A projected source credit counts its receipts in this past.
    return prefix, tuple(seen)


def indexed(rows):
    for row in rows:
        pr, s, route, command, n, bits, log, raw, marks, _, _ = row
        books = tuple(map(bytes.fromhex, raw))
        returns = [j + 1 for j, x in enumerate(books[0]) if x == 3]
        ticks = [
            j for j, (a, b) in enumerate(zip(returns, returns[1:]), 1) if b == a + 4
        ]
        # The menus are indexed by the published spacing. For the unequal
        # panels the two schedules 0 and 1 have fourth ticks 43+2s and 49+2s.
        fourth = 39 + 2 * s + 2 * ({0: 2, 1: 5}.get(n, n))
        assert ticks[:4] == [20 + 2 * s, 21 + 2 * s, 39 + 2 * s, fourth]
        if n == 1:
            assert books[1][6 * fourth - 6] >= 3
        key = pr, s, route, command, bits
        yield key, fourth, (books, returns, log, marks[0])


def compare(key, k, early, late):
    """Compare two runs where k is the fourth tick of the earlier schedule."""
    pr = key[0]
    a, ra, _, front_a = early
    b, rb, _, front_b = late
    assert a[0][: 7 * k - 3] == b[0][: 7 * k - 3]
    assert (a[0][7 * k - 3], b[0][7 * k - 3]) == (3, 0)
    assert ra[k - 1] == rb[k - 1] == 7 * k - 6
    assert ra[k] - ra[k - 1] == 4 and rb[k] - rb[k - 1] == 7
    assert front_a[:k] == front_b[:k]
    assert a[1][: 6 * k - 6] == b[1][: 6 * k - 6]
    assert a[1][6 * k - 6] == 2 and b[1][6 * k - 6] >= 3
    histories = []
    for is_early, (books, returns, log, marks) in enumerate((late, early)):
        w = books[1]
        assert w[6 * k - 8 : 6 * k - 6] == bytes([4, 1])
        assert ([8, 6 * k - 7, 1] in log) == bool(is_early)
        links = DISPATCH["routes"](pr, books)
        stop, payer, sent = links[0][k - 1]
        assert stop + 1 == returns[k - 1] and payer == 1
        assert sent + 1 == 6 * k - 2 + is_early
        assert w[sent] == 0 and w[:sent].count(0) == k - 1
        assert w[:sent].count(4) == 2 * k - 2
        before, old = past(books, links, stop)
        now, credit = past(books, links, stop + 1)
        assert len(before[1]) == 6 * k - 8
        assert old[1] == 3 * k - 5
        assert len(now[1]) == sent + 1 and credit[1] == 3 * k - 2 + is_early
        assert credit[7] == marks[k - 1]
        # A grant follows the listed local length. Compare only grants
        # followed by an entry in the past, regardless of interleaving.
        grants = tuple(
            sorted((u, j, n) for u, j, n in log if j < len(before[IDS.index(u)]))
        )
        histories.append((before, grants, credit))
    assert histories[0][:2] == histories[1][:2]
    diff = tuple(x - y for x, y in zip(histories[1][2], histories[0][2], strict=True))
    assert diff in ((0, 1, 0, 0, 0, 0, 2, 0), (0, 1, 0, 0, 0, 1, 2, 0))
    return diff[5]


def check():
    pairs = Counter()
    deltas = Counter()
    total = 0
    for name, rows in (
        ("regular", F["T"]["records"]()),
        ("further", F["C"]["records"]()),
        ("unequal", F["U"]["records"](F["T"])),
    ):
        panel = {}
        for key, k, trial in indexed(rows):
            group = panel.setdefault(key, {})
            assert k not in group
            group[k] = trial
            total += 1
        for key, group in panel.items():
            assert len(group) == (3 if name == "regular" else 2)
            for k, j in combinations(sorted(group), 2):
                deltas[compare(key, k, group[k], group[j])] += 1
                pairs[name] += 1
    assert total == 704 and pairs == {"regular": 384, "further": 32, "unequal": 128}
    assert deltas == {0: 272, 1: 272}
    return dict(pairs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Matched comparisons", check())
