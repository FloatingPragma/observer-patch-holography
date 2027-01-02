"""Four complete-turn intervals and a control with two mark tests. RENEW.md."""

from bisect import bisect_left
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CASES = {2: (0, 216), 3: (0, 215), 4: (0, 214), 317: (2, 97), 723: (2, 96)}


def records(directory):
    c = run_path(str(directory / "cycles.py"))
    b = run_path(str(directory / "boundaries.py"))
    doors, slots = c["D"], c["W"]["SLOTS"]
    data = c["panel"]()
    assert [key for key, *_ in data] == [[r, 0, 0, 0, 113, 118] for r in (False, True)]
    runs = {}
    for (rev, *_), *rows in data:
        for x, (grant, start, *laps) in zip(CASES, rows, strict=True):
            assert grant == [3, x, 10, 1040 - x] and start == [121, 122]
            assert len(laps) == 104
            marks = {19: [0], 40: [0]}
            cuts = {19: [0], 40: [0]}
            histories = {19: [], 40: []}
            for words, raw in laps:
                books = {}
                for u, word in zip(doors, words, strict=True):
                    books[u] = [
                        -doors[u][k] if k < 3 else slots[rev, u][k - 3]
                        for k in bytes.fromhex(word)
                    ]
                # Match by directed ordinal. Recompute all paths lying
                # wholly within this purchase using just signed books.
                past = b["propagate"](books, b["payments"](books))
                for t, (u, v) in enumerate([(19, 40), (40, 19)]):
                    histories[u].extend(books[u])
                    offset = cuts[v][-1]
                    incoming = [max(k - start[1 - t], offset) for k in raw[t]]
                    assert incoming == [k + offset for k in past[u]]
                    marks[u].extend(incoming)
                for u in marks:
                    cuts[u].append(len(marks[u]) - 1)
            for u, n, pattern in [
                (19, 9984 + 12 * x, [8, 0, 8, -8, 8, 0]),
                (40, 22464 - 12 * x, [23, -23, 23, 0, 23, 0]),
            ]:
                assert n % 3 == 0 and cuts[u][-1] == n
                assert histories[u] == pattern * (n // 3)
                assert marks[u] == sorted(marks[u])
            a, d = marks[19], marks[40]
            assert (d[3], bisect_left(d, 93)) == CASES[x]
            assert CASES[x][1] <= cuts[40][1]  # Both tests precede the first barrier.
            runs[rev, x] = a, d, cuts
    return runs


def obstruction(runs, rev):
    intervals = [(40, 415, 445), (19, 554, 587), (40, 737, 776), (19, 329, 350)]
    assert [j - i for u, i, j in intervals] == [3 * m for m in (10, 11, 13, 7)]
    contrast = Q(1)
    for t, (x, lap, m, n) in enumerate(
        [
            (723, 4, 554, 445),
            (317, 5, 739, 587),
            (4, 4, 329, 778),
            (317, 3, 421, 350),
        ]
    ):
        a, d, cuts = runs[rev, x]
        u, i, j = intervals[t]
        v, k, h = intervals[(t + 1) % 4]
        # Outer first receipt k precedes inner first i.
        # Inner last j precedes outer last h, in this very purchase.
        for w, s, e in [(u, i, j), (v, k, h)]:
            assert cuts[w][lap - 1] < s < e <= cuts[w][lap]
        past = {19: a, 40: d}
        assert past[u][i] == m >= k and past[v][h] == n >= j
        contrast *= Q(cuts[v][-1], cuts[u][-1])
    assert contrast == Q(785846034875, 708397413183)
    assert contrast > Q(1013, 1000) ** 8 > 1


def control(runs, early=True, late=True):
    # Compute the exponent at 40 recursively. The only local data are
    # the ordinal and the available answers to the enabled mark tests.
    exponents = dict.fromkeys(runs, 0)
    threshold = {}
    for key, (a, d, _) in runs.items():
        assert Q(4, 9) < Q(len(a) - 1, len(d) - 1) < Q(36, 25)
        assert len(a) <= 18661 and len(d) <= 22441
        threshold[key] = bisect_left(d, 93)
    eps = Q(1, 60000)
    assert 1 + eps < 2 * Q(2, 3)
    assert (2 + Q(22440, 30000) + eps) * Q(6, 5) < 4
    for j in range(1, 22441):
        groups, latest = {}, {}
        for key, (a, d, _) in runs.items():
            if j >= len(d):
                continue
            flag = early and j >= 3 and d[3] > 0
            crossing = threshold[key] if late and j >= threshold[key] else 0
            group = groups[key] = (flag, crossing)
            latest[group] = max(latest.get(group, 0), d[j])
        for key, group in groups.items():
            a, d, _ = runs[key]
            m = exponents[key] = max(exponents[key], latest[group])
            assert d[j] <= m <= 18660
            if m >= bisect_left(a, j):
                return j
    return None


def check(directory=HERE):
    runs = records(directory)
    for rev in (False, True):
        obstruction(runs, rev)
    assert control(runs) is None
    assert control(runs, early=False) == 7
    assert control(runs, late=False) == 98
    print("Five splits, both priorities, 104 clearances each.")
    print("Four interval transfers fail. Two mark tests at 40 admit a fit.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
