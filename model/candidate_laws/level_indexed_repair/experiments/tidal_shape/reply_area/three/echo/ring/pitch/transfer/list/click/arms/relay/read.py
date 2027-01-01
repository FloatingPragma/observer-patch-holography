"""Separate relay residence and transfer duration using registered payments only."""

from bisect import bisect_left
from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).resolve().parents[1] / "dispatch.py"))
T = 8192
HOP = T // 8
STEP = T // 128


def reports(h, z, front):
    pairs = []
    for pos, k, _ in h:
        t = (pos - k + 1) // 3
        if 280 < t <= 284:
            j = bisect_left(front[0], k)
            n = bisect_left(front[1], j + 1)
            pairs.append(((h[n][0] - n) // 3 - t, t, n, j))
    assert sorted(x[0] for x in pairs) == [5, 7]
    return sorted(pairs)


def precedes(paid, u, start, v, stop):
    """Walk local prefixes backwards through matched issues."""
    latest = [-1] * len(paid)
    stack = [(v, stop)]
    while stack:
        i, pos = stack.pop()
        if pos <= latest[i]:
            continue
        if i == u and pos >= start:
            return True
        stack.extend((j, k) for x, j, k in paid[i] if latest[i] < x <= pos)
        latest[i] = pos
    return False


def bounds(paid, work, pair):
    # 19's s-3 precedes 40's s. 40's r precedes 19's r+2.
    a, b = work[0], work[7]
    s = next(i for i in range(4, 7) if precedes(paid, 0, a[i - 3], 7, b[i]))
    r = next(i for i in range(446, 442, -1) if precedes(paid, 7, b[i], 0, a[i + 2]))
    assert r - s >= 438
    _, _, n, j = pair[1]
    for i, k in ((0, n), (7, j)):
        pos, u, issue = paid[i][k]
        turn = (pos - k) // 3
        assert work[i][turn] < pos < work[i][turn + 1]
        (receipt,) = [x for x, p, y in paid[u] if p == i and y == work[i][turn]]
        assert receipt < issue
        if i == 7:
            assert (D["P"]["IDS"][u], issue - receipt) in ((23, 2), (23, 3))
    assert 2 * STEP * 438 > 5 * T
    # Compare with a mean local gap at 23 without fixing 23's clock rate.
    first, relay, early = paid[7][0]
    assert relay == 4 and first < b[3]
    (late,) = [x for x, v, y in paid[relay] if v == 7 and y == b[448]]
    assert 0 < late - early <= 1354
    assert 445 * 438 > 5 * 28 * (late - early)


def witness(books, paid, work, pair):
    """Assign each receipt its issuer's date plus HOP. Solve local inequalities."""
    fixed = {}
    for i, items in work.items():
        for turn, x in items.items():
            fixed[i, x] = turn * T - (T // 2 if i == 7 else 0)
    for _, _, n, j in pair:
        for i, k in ((0, n), (7, j)):
            pos, u, issue = paid[i][k]
            fixed[u, issue] = fixed[i, work[i][(pos - k) // 3]] + T // 2 - HOP

    links = defaultdict(list)
    labels = {}
    for i, book in enumerate(books):
        for pos, value in enumerate(book):
            if value < 3:
                labels[i, pos] = ((i, pos), 0)
        for pos, u, issue in paid[i]:
            labels[i, pos] = ((u, issue), HOP)
        for pos in range(1, len(book)):
            a, da = labels[i, pos - 1]
            b, db = labels[i, pos]
            gap = 2 * STEP if i in (1, 4) else 1
            links[a].append((b, gap + da - db))
    times = defaultdict(int, fixed)
    queue = deque(node for node, delta in labels.values() if delta == 0)
    pending = set(queue)
    count = Counter()
    while queue:
        a = queue.popleft()
        pending.remove(a)
        for b, delta in links[a]:
            if times[b] < times[a] + delta:
                assert b not in fixed
                times[b] = times[a] + delta
                if b not in pending:
                    count[b] += 1
                    assert count[b] <= len(labels)
                    pending.add(b)
                    queue.append(b)
    return {k: times[node] + delta for k, (node, delta) in labels.items()}


def flight(paid, times, begin, end):
    """All sums of edge durations along causal paths, allowing any relay waits."""
    reached = [set() for _ in paid]
    reached[begin[0]].add(0)
    send = {}
    for i, row in enumerate(paid):
        for p, j, q in row:
            if times[begin] <= times[j, q] < times[i, p] <= times[end]:
                send[j, q] = (i, p)
    arrivals = {}
    for event in sorted((*send.keys(), *send.values()), key=times.get):
        i = event[0]
        if event in send:
            v = send[event]
            arrivals[v] = {x + times[v] - times[event] for x in reached[i]}
        else:
            reached[i].update(arrivals[event])
    return reached[end[0]]


def verify(books, paid, work, pair, dates, shift):
    # Move just the 8->19 issue returning the six trip. Keep its receipt fixed.
    _, _, last, _ = pair[1]
    _, u, x = paid[0][last]
    assert D["P"]["IDS"][u] == 8
    times = dates.copy()
    times[u, x] += shift
    for i, book in enumerate(books):
        gap = STEP if i in (1, 4) else 1
        assert all(times[i, q] - times[i, q - 1] >= gap for q in range(1, len(book)))
        for pos, v, issue in paid[i]:
            expected = HOP - shift if (i, pos) == (0, paid[0][last][0]) else HOP
            assert times[i, pos] - times[v, issue] == expected > 0
    for i, items in work.items():
        for turn, pos in items.items():
            assert times[i, pos] == turn * T - (T // 2 if i == 7 else 0)
    legs = []
    for _, start, n, j in pair:
        away = paid[7][j][0]
        home = paid[0][n][0]
        reply = (away - j) // 3 + 1
        assert flight(paid, times, (0, work[0][start + 1]), (7, away)) == {5 * HOP}
        assert flight(paid, times, (7, work[7][reply]), (0, home)) == {
            5 * HOP - (shift if n == last else 0)
        }
        legs.append(
            times[7, away]
            - times[0, work[0][start + 1]]
            + times[0, home]
            - times[7, work[7][reply]]
        )
    assert legs == [4 * T, 6 * T]


def check():
    counts = Counter()
    for pr, _, _, raw, front, _ in D["E"]["load"]():
        books = tuple(map(bytes.fromhex, raw))
        if D["E"]["word"](books[0]) != "4222":
            continue
        h = D["marks"](books[0], front[1], True)
        z = D["marks"](books[7], front[0], False)
        assert D["backwards"](pr, books, h, z) == (
            (5, (1,), (1,), 0, 0),
            (7, (1,), (1,), 0, 0),
        )
        pair = reports(h, z, front)
        paid = D["routes"](pr, books)
        work = {
            i: dict(enumerate((p for p, v in enumerate(books[i]) if v == 2), 1))
            for i in (0, 7)
        }
        bounds(paid, work, pair)
        dates = witness(books, paid, work, pair)
        for shift in (-STEP, 0, STEP):
            verify(books, paid, work, pair, dates, shift)
        counts[pr] += 1
    assert counts == {False: 20, True: 20}
    print(
        "4222 histories",
        sum(counts.values()),
        "leg sums 4 and 6, flight differences +1/128, 0, -1/128",
    )
    return sum(counts.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
