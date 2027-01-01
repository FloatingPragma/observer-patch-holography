"""Bound the common per-payment delay and compare two directions of travel."""

from bisect import bisect_left
from collections import Counter
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).resolve().with_name("phases.py")))
D = F["D"]
E = D["E"]
ids = D["P"]["IDS"]


def pairs(paid, u, v):
    # u's issue, v's receipt, v's next issue to u, u's receipt
    j = 0
    back = [(s, r) for r, w, s in paid[u] if w == v]
    for i, w, x in paid[v]:
        if w != u:
            continue
        while j < len(back) and back[j][0] <= i:
            j += 1
        if j == len(back):
            break
        y, z = back[j]
        assert z > x
        yield x, i, y, z


def local_test(books, paid):
    def words(u, v):
        # Include the final entry, exclude the first, for each local interval.
        return {
            (books[u][x + 1 : z + 1], books[v][i + 1 : y + 1])
            for x, i, y, z in pairs(paid, u, v)
        }

    a = words(4, 7)
    b = words(7, 4)
    # 23's one or two entries enclose the same two issues at 40.
    terminal = next(s for s, t in a if len(s) == 1 and t == bytes([1, 2]))
    assert (bytes([1]) + terminal, bytes([1, 2])) in a
    # A reverse exchange at 40 encloses at least two entries at 23.
    assert any(len(s) == 2 and len(t) >= 2 for s, t in b)


def alternatives(dates, paid, reciprocal):
    # Scale by four. Shift only receipt times on 8 -> 3 (and optionally back).
    for change in (-1, 1):
        moved = [[4 * t for t in row] for row in dates]
        for u, entries in enumerate(paid):
            for r, v, s in entries:
                if (ids[v], ids[u]) == (8, 3) or (
                    reciprocal and (ids[v], ids[u]) == (3, 8)
                ):
                    moved[u][r] += change
        delays = {}
        for u, row in enumerate(moved):
            assert all(a < b for a, b in zip(row, row[1:]))
            for r, v, s in paid[u]:
                d = row[r] - moved[v][s]
                assert delays.setdefault((ids[v], ids[u]), d) == d > 0
        assert delays[8, 3] == 400 + change
        assert delays[3, 8] == 400 + (change if reciprocal else 0)


def witness(books, paid, delay, gap, anchor=None, *, lead=None, clocks=None):
    # Each issue has one variable. A linked receipt uses the same variable
    # plus delay. Relax the adjacent inequalities within each local book.
    # Optional stricter test in spacing.py. All sponsor issues get dates.
    # The translation by 6000 keeps the lower-bound search nonnegative.
    period = 1000 if lead is None else 3000
    offsets = [0]
    for b in books:
        offsets.append(offsets[-1] + len(b))
    times = [0] * offsets[-1]
    fixed = {}
    lines = []
    for u, b in enumerate(books):
        line = []
        receipts = iter(paid[u])
        turn = 0
        for i, x in enumerate(b):
            if x < 3:
                p = offsets[u] + i
                if clocks is None and u in (0, 7) and (x == 2 or lead is not None):
                    turn += 1
                    if lead is None:
                        value = turn * 1000 - (500 if u else 0)
                    else:
                        value = 6000 + turn * 1000 - (lead - 1000 if u else 0)
                    fixed[p] = times[p] = value
                line.append((p, 0))
            else:
                r, v, s = next(receipts)
                assert i == r
                line.append((offsets[v] + s, delay))
        lines.append(line)
    if clocks is not None:
        assert lead is None and anchor is None
        for u, labels in clocks.items():
            for (k, d), value in zip(lines[u], labels, strict=True):
                assert fixed.setdefault(k, value - d) == value - d
                times[k] = value - d
    if anchor:
        c, bt, x, y = anchor
        for i, t in [(c - 1, bt + x), (c, bt + y)]:
            k = offsets[4] + i
            fixed[k] = times[k] = t
    for step in range(100):
        changed = False
        for line in lines:
            low = 0
            for k, d in line:
                date = times[k] + d
                if date < low:
                    assert k not in fixed, (delay, k, date, low, step)
                    times[k] = low - d
                    changed = True
                    date = low
                low = date + gap
        if not changed:
            break
    else:
        raise AssertionError("No witness found")
    dates = [[times[k] + d for k, d in line] for line in lines]
    for u, line in enumerate(dates):
        assert all(a + gap <= b for a, b in zip(line, line[1:]))
        assert all(line[r] - dates[v][s] == delay for r, v, s in paid[u])
    assert all(times[k] == value for k, value in fixed.items())
    if anchor:
        assert dates[4][c + 1] == bt + period + delay
    if clocks is not None:
        assert all(dates[u] == t for u, t in clocks.items())
    return dates


def short(paid, turns, u):
    # A dispatch and a causal reply within one working turn.
    for r, v, s in paid[u]:
        n = bisect_left(turns[u], r)
        if 0 < n < len(turns[u]):
            i = bisect_left(paid[v], (s,))
            for _, w, t in reversed(paid[v][:i]):
                if w == u:
                    if t == turns[u][n - 1]:
                        return True
                    break
    return False


def first(paid, src, start):
    # Find the earliest entry in every book reachable from the last launch.
    top = [float("inf")] * len(paid)
    top[src] = start
    while True:
        prior = list(top)
        for u, entries in enumerate(paid):
            for r, v, s in entries:
                if r >= top[u]:
                    break
                if top[v] <= s:
                    top[u] = r
                    break
        if prior == top:
            break
    return top


def paths(paid, src, start, dst, last):
    # Include repeated vertices and every eligible intermediate issue.
    top = first(paid, src, start)
    assert top[dst] == last, (dst, last, top)
    answer = []

    def visit(u, r, tail):
        received, v, i = paid[u][bisect_left(paid[u], (r,))]
        assert received == r
        p = ((v, i, u, r),) + tail
        if v == src:
            assert i == start
            answer.append(p)
        else:
            for j, _, _ in reversed(paid[v][: bisect_left(paid[v], (i,))]):
                if j < top[v]:
                    break
                visit(v, j, p)

    visit(dst, last, ())
    return answer


def pair(paid, books, front):
    h = D["marks"](books[0], front[1], True)

    ans = []
    f, w = front
    for pos, k, _ in h:
        turn = (pos - k + 1) // 3
        if not 280 < turn <= 284:
            continue
        j = bisect_left(f, k) + 1
        n = bisect_left(w, j) + 1
        time = (h[n - 1][0] - n + 1) // 3 - turn
        trips = []
        counts = []
        for src, srcn, dst, dstn in ((0, k, 7, j), (7, j, 0, n)):
            count = max(D["options"](paid, src, srcn, dst, dstn))
            counts.append(count)
            after = paid[src][srcn - 1][0] + 1
            end = paid[dst][dstn - 1][0]
            launch = [a for a in range(after, len(books[src])) if books[src][a] == 2][
                count - 1
            ]
            choices = paths(paid, src, launch, dst, end)
            trips.append(
                tuple(sorted(tuple(ids[v] for v, _, _, _ in p) for p in choices))
            )
        ans.append((time - counts[0], counts[1], *trips, j))
    return sorted(ans)


def bridge(pr, books, paid, turns, j):
    # The offset of observer 40 is arbitrary. Eliminate it using a
    # comparison at each end of the recorded run.
    a, b = turns[0], turns[7]
    early = next(k for k in range(1, 4) if first(paid, 0, a[k - 1])[7] < b[k + 2])
    late = next(
        i for i in range(446, 442, -1) if first(paid, 7, b[i - 1])[0] < a[i + 1]
    )
    assert (late + 2 - early) * 438 <= 443 * (late - early - 3)
    r, u, c = paid[7][j - 1]
    t = bisect_left(b, r)
    assert 0 < t < len(b) and b[t] - r == 2
    assert u == 4 and ids[u] == 23
    assert books[u][c - 1 : c + 1] == bytes((2, 0))
    assert any(v == 7 and s == b[t - 1] and p < c - 1 for p, v, s in paid[u])
    assert (c + 1, 7, b[t]) in paid[u]
    dates = F["fixed_issues"](books)
    bt = dates[40, b[t - 1]]
    for offset, m in [(-1, 3), (0, 5), (1, 7)]:
        dates[23, c + offset] = bt + m * F["U"] // 6
    F["ordered"](pr, books, dates)
    return c, t * 1000 - 500


def check():
    seen = Counter()
    lo = (19, 8, 3, 10, 23, 40)
    hi = (19, 8, 21, 38, 23, 40)
    for pr, _, _, raw, front, _ in E["load"]():
        books = tuple(map(bytes.fromhex, raw))
        key = E["word"](books[0])
        paid = D["routes"](pr, books)
        turns = [[i for i, x in enumerate(book) if x == 2] for book in books]
        local_test(books, paid)
        assert all(short(paid, turns, u) for u in (0, 7))
        if key != "4222":
            for d in (0, 500):
                witness(books, paid, d, 0)
            strict = witness(books, paid, 100, 1)
        if key in ("4222", "2422"):
            trips = pair(paid, books, front)
            found = [(x, y, out, back) for x, y, out, back, _ in trips]
            if key == "4222":
                assert found == [
                    (4, 1, (lo[:-1],), (hi[:0:-1],)),
                    (6, 1, (hi[:-1],), (lo[:0:-1],)),
                ]
                a = bridge(pr, books, paid, turns, trips[1][-1])
                # All four weak vertices. Two strict extensions fix u=v=350
                # while changing 40's local turnaround from 150 to 50.
                for d, x, y in (
                    (0, 0, 0),
                    (0, 0, 1000),
                    (0, 1000, 1000),
                    (500, 500, 500),
                ):
                    witness(books, paid, d, 0, (*a, x, y))
                for d in (150, 100):
                    strict = witness(books, paid, d, 1, (*a, 300 + d, 650 + d))
                    r, _, _ = paid[7][trips[1][-1] - 1]
                    reply = turns[7][bisect_left(turns[7], r)]
                    assert strict[7][reply] - strict[7][r] == 350 - 2 * d
            else:
                assert found == [
                    (6, 2, (hi[:-1],), (hi[:0:-1],)),
                    (7, 1, (lo[:-1],), (lo[:0:-1],)),
                ]
            alternatives(strict, paid, key == "2422")
        seen[key] += 1
    assert seen == {
        "4222": 40,
        "2422": 38,
        "2224": 38,
        "2242": 40,
        "2244": 34,
        "2442": 30,
        "4224": 30,
        "4422": 32,
    }
    print("Checked", seen)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
