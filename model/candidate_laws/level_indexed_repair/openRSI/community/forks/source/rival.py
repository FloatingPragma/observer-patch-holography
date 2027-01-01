"""Test the extra home using a single gap in the local book at 38."""

from bisect import bisect_right
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cut.py"))
S = C["helper"]
X = S["X"]
D = {**S["D"], 1: (500, X, 64), 500: (X, X, 1)}
LIMIT = 520


def initial_offsets(u, parent, free):
    """Visits to the first and second children before the first reply."""
    if free:
        return list(product(range(2), repeat=2))
    p = D[u].index(parent)
    return [
        tuple(int((i - k) % 3 < (p - k) % 3) for i in range(3) if i != p)
        for k in range(3)
    ]


def charges(arms, indices, limit, positions=None):
    if positions is None:
        positions = indices
    maps = {}
    for w, count in arms.items():
        for offset in range(2):
            values = tuple(
                k + offset - w[pos + offset]
                for k, pos in zip(indices, positions, strict=True)
            )
            maps.setdefault(offset, Counter())[values] += count
        assert len(w) >= limit
    return maps


def arrivals(a, b):
    """Number of parent calls needed for reply k+1."""
    return tuple(k + 1 + x + y for k, (x, y) in enumerate(zip(a, b, strict=True)))


def responses(u, parent, free):
    if u == X:
        return Counter({(0,) * (LIMIT + 1): 1})
    a, b = [
        charges(responses(v, u, free), range(LIMIT), LIMIT + 1)
        for v in D[u]
        if v != parent
    ]
    result = Counter()
    for x, y in initial_offsets(u, parent, free):
        for (left, n), (right, m) in product(a[x].items(), b[y].items()):
            times = arrivals(left, right)
            result[tuple(bisect_right(times, k) for k in range(LIMIT + 1))] += n * m
    return result


def full(u, period, free):
    """Extend complete periods after each descendant has issued at least once."""
    words = responses(u, 33, free)
    out = Counter()
    for w, count in words.items():
        step = w[300 + period] - w[300]
        assert all(w[k + period] - w[k] == step for k in range(300, LIMIT + 1 - period))

        def at(k):
            q, r = divmod(k - 300, period)
            return w[300 + r] + step * q

        out[w + (at(10686), at(10687), at(10688))] += count
    return charges(
        out, [*range(472), 10686, 10687], LIMIT + 4, [*range(472), LIMIT + 1, LIMIT + 2]
    )


def alternatives(free, calls, replies):
    assert (calls, replies) == (23885, 10687)
    a, b = full(96, 123, free), full(0, 8, free)
    passed = tried = 0
    gaps = set()
    for x, y in initial_offsets(33, 38, free):
        for (left, n), (right, m) in product(a[x].items(), b[y].items()):
            tried += n * m
            if (
                not replies + left[-2] + right[-2]
                <= calls
                < replies + 1 + left[-1] + right[-1]
            ):
                continue
            passed += n * m
            bills = arrivals(left[:-2], right[:-2])
            gaps.add(tuple(j - i for i, j in zip(bills, bills[1:])))
    if not free:
        assert tried == 3**9 and passed == 676
    else:
        assert tried == 4**9 and passed == 3654
    assert len(gaps) == 256
    print("Free order", free, "assignments", tried, "passing", passed)
    return gaps


def recurrent():
    arms = run_path(str(HERE.parent / "pulses.py"))["arms"]

    def cycle(doors):
        return [t for _, _, t in arms(doors, 33, 38)]

    a, b = cycle(S["D"]), cycle(D)
    assert len(a) == 1 and len(a[0]) == 1128
    assert len(b) == 3 and all(len(t) == 984 for t in b)

    def windows(table, n):
        return {(t + t)[j : j + n] for t in table for j in range(len(t))}

    assert len(windows(a, 170) & windows(b, 170)) == 8
    assert not windows(a, 171) & windows(b, 171)
    return windows(b, 171)


def check():
    larger = recurrent()
    for words, peers, _, _ in S["captures"]():
        w = words[38]
        replies = [i for i, k in enumerate(w[::2]) if k == 3 + peers[38].index(33)]
        calls = w.count(S["D"][38].index(33))
        deltas = [b - a for a, b in zip(replies, replies[1:])]
        assert all(x % 3 == 0 for x in deltas)
        g = tuple(x // 3 for x in deltas)
        assert {a[-1] for a in larger if a[:170] == g[300:470]} == {2}
        assert g[470] == 3
        candidates = alternatives(True, calls, len(replies))
        assert candidates == alternatives(False, calls, len(replies))
        assert all(any(z[i] == g[i] for z in candidates) for i in range(93))
        assert {z[93] for z in candidates} == {1, 2} and g[93] == 3
        for start, k in [(0, 47), (300, 11)]:
            assert (
                max(
                    next(i for i in range(171) if z[start + i] != g[start + i])
                    for z in candidates
                )
                == k
            )
        print("Gap 94 in receipts", deltas[93], "rival values 3 or 6")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
