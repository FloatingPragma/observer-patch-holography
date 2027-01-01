"""Which dispatches can carry a first report? Trace the signed books backwards."""

from pathlib import Path
from runpy import run_path
from bisect import bisect_left
from collections import Counter, defaultdict

E = run_path(str(Path(__file__).resolve().with_name("echo.py")))
P = E["P"]


def routes(pr, books):
    # Link each receipt to exactly one earlier issue on that directed door.
    ids = P["IDS"]
    slots = P["slots"](pr)
    issues = defaultdict(list)
    paid = [[] for _ in ids]
    for i, book in enumerate(books):
        for pos, x in enumerate(book):
            if x < 3:
                v = P["NEAR"][i][x]
                if v != 42:
                    issues[ids[i], v].append(pos)
    used = Counter()
    for i, book in enumerate(books):
        for pos, x in enumerate(book):
            if x >= 3:
                u = slots[ids[i]][x - 3]
                edge = (u, ids[i])
                paid[i].append((pos, ids.index(u), issues[edge][used[edge]]))
                used[edge] += 1
    assert all(len(items) == used[k] for k, items in issues.items())
    return paid


def options(paid, source, k, dest, j):
    # Walk a first report backwards. Allow waiting and either route through the ring.
    begin = paid[source][k - 1][0]
    sent = begin - (k - 1)
    assert sent % 3 == 0
    result = set()
    pending = [(paid[dest][j - 1], frozenset({dest}))]
    while pending:
        (_, u, issue), seen = pending.pop()
        if u in seen:
            continue
        if u == source:
            if issue > begin:
                before = bisect_left(paid[u], (issue,))
                # Both endpoints send through one live door every turn. Every
                # earlier dispatch after this receipt can wait at the first relay.
                result.update(range(1, (issue - before) // 3 + 2 - sent // 3))
        else:
            # On a simple path it suffices to consider the most recent incoming
            # message from each neighbour. Its earlier messages are allowed as well.
            newest = {}
            for r in reversed(paid[u][: bisect_left(paid[u], (issue,))]):
                if r[1] in seen or r[1] in newest:
                    continue
                newest[r[1]] = r
            for r in newest.values():
                pending.append((r, seen | {u}))
    assert result
    return tuple(sorted(result))


def backwards(pr, books, h, z):
    paid = routes(pr, books)
    w = [x[2] for x in h]
    f = [x[1] for x in z]
    ans = []
    for pos, k, _ in h:
        t = (pos - k + 1) // 3
        if not 280 < t <= 284:
            continue
        j = bisect_left(f, k) + 1
        n = bisect_left(w, j) + 1
        duration = (h[n - 1][0] - n + 1) // 3 - t
        a = options(paid, 0, k, 7, j)
        b = options(paid, 7, j, 0, n)
        # If a later receipt also crosses for the first time on that report,
        # keep only possible dispatches that already carry the later receipt.
        u, v = f[j - 1], w[n - 1]
        i = (h[u - 1][0] - u + 1) // 3 - t
        m = (z[v - 1][0] - v + 1) // 3 - (z[j - 1][0] - j + 1) // 3
        assert tuple(x - i for x in a if x > i) == options(paid, 0, u, 7, j)
        assert tuple(x - m for x in b if x > m) == options(paid, 7, v, 0, n)
        ans.append((duration, a, b, i, m))
    return tuple(sorted(ans))


def marks(book, front, home):
    marks = []
    for i, x in enumerate(book):
        if x < 3:
            continue
        assert (i - len(marks)) % 3 == 0
        count = len(marks) + 1
        peer = front[count - 1]
        marks.append((i, count, peer) if home else (i, peer, count))
    assert len(front) == len(marks)
    return marks


def check():
    cases = {}
    n = Counter()
    for pr, _, _, raw, front, _ in E["load"]():
        books = tuple(bytes.fromhex(x) for x in raw)
        key = E["word"](books[0])
        h, z = marks(books[0], front[1], True), marks(books[7], front[0], False)
        pair = backwards(pr, books, h, z)
        assert len(pair) == 2 and cases.setdefault(key, pair) == pair
        n[key] += 1
    assert cases["4222"] == ((5, (1,), (1,), 0, 0), (7, (1,), (1,), 0, 0))
    assert cases["2422"] == ((8, (1,), (1,), 0, 0), (8, (1, 2), (1, 2), 0, 0))
    assert n["4222"] == 40 and n["2422"] == 38
    for key in sorted(cases):
        print(key, n[key], cases[key])
    return cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
