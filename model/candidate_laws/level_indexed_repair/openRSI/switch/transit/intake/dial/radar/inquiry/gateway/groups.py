"""Test one spacing for all local groups of up to three successive issues."""

from collections import Counter, deque
from itertools import accumulate
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).resolve().with_name("service_times.py")))
INTERIOR = (2, 3, 5, 6)
STEP = 250


def groups(b):
    # Divide each interior run at every receipt and after three consecutive
    # issues. Only group beginnings receive independent dates.
    off = list(accumulate(map(len, b), initial=0))
    group = {}
    for u, book in enumerate(b):
        first = 0
        for i, x in enumerate(book):
            if x >= 3:
                continue
            if u not in INTERIOR or i == 0 or book[i - 1] >= 3 or i - first == 3:
                first = i
            group[off[u] + i] = off[u] + first, STEP * (i - first)
    return off, group


def fit(b, paid, fixed, off, group, d, margin=1):
    # Each issue or receipt has a group variable and a known offset.
    lines = []
    pins = {}
    edges = [[] for _ in range(off[-1])]
    for u, book in enumerate(b):
        line = []
        delivered = iter(paid[u])
        for i, x in enumerate(book):
            if x < 3:
                k, a = group[off[u] + i]
            else:
                r, v, s = next(delivered)
                assert r == i
                k, a = group[off[v] + s]
                a += d
            if u in fixed and fixed[u][i] is not None:
                date = fixed[u][i] - d * int(u in (1, 4)) - a
                assert pins.setdefault(k, date) == date
            if i:
                previous, delta = line[-1]
                if previous == k:
                    assert a > delta
                else:
                    edges[previous].append((k, delta - a + margin))
            line.append((k, a))
        lines.append(line)
    dates = [0] * off[-1]
    for i, x in pins.items():
        dates[i] = x
    active = deque(i for i, e in enumerate(edges) if e)
    queued = set(active)
    steps = 0
    while active:
        i = active.popleft()
        queued.remove(i)
        steps += 1
        if steps > 100 * len(edges):
            raise RuntimeError("No witness constructed")
        for j, w in edges[i]:
            if dates[i] + w > dates[j]:
                assert j not in pins, (i, j, dates[i] + w, dates[j])
                dates[j] = dates[i] + w
                if j not in queued:
                    active.append(j)
                    queued.add(j)
    t = [[dates[k] + a for k, a in line] for line in lines]
    for u, row in enumerate(t):
        assert all(x + margin <= y for x, y in zip(row, row[1:]))
        assert all(row[r] - t[v][s] == d for r, v, s in paid[u])
        if u in fixed:
            assert all(
                x is None or x == y + d * int(u in (1, 4))
                for x, y in zip(fixed[u], row, strict=True)
            )
        else:
            for i, op in enumerate(b[u]):
                if op < 3:
                    first = group[off[u] + i][0] - off[u]
                    assert row[i] - row[first] == (i - first) * STEP
    return t


def check():
    counts = Counter()
    for name, pr, b, first in S["menu"]():
        paid = S["D"]["routes"](pr, b)
        fixed = S["appointments"](b, paid, pr, first)
        off, key = groups(b)
        # The weak endpoints and one strict interior assignment suffice.
        for d, margin in ((0, 0), (250, 0), (100, 1)):
            fit(b, paid, fixed, off, key, d, margin)
        counts[name] += 1
        if counts[name] == 1:
            print(name, flush=True)
    assert counts == S["COUNTS"]
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
