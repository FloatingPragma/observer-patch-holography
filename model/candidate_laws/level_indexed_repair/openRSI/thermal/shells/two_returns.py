"""Two committed returns on all seven settings and a third on a pair."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
NEWS = run_path(str(HERE / "news.py"))
S = NEWS["S"]
P = run_path(str(HERE / "price.py"))


def via_eight(book, u, after, v):
    # Directed contact ordinals. All positions are one-based signed entries.
    for a, b in ((u, 8), (8, v)):
        send = book[a].index(-b, after) + 1
        ordinal = book[a][:send].count(-b)
        after = [i for i, k in enumerate(book[b], 1) if k == a][ordinal - 1]
    return send, after


def past(words, rev):
    book = P["B"]["P"]["decode"](words, rev)
    edges, order = P["graph"](book)
    # Latest reachable receipts since the cut. Old opening marks count as zero.
    latest, seen = {}, [0, 0]
    for u, i in order:
        row = [0, 0]
        for p in edges[u, i]:
            row = [max(x, y) for x, y in zip(row, latest[p], strict=True)]
        if u in (19, 40) and book[u][i - 1] > 0:
            j = int(u == 40)
            seen[j] += 1
            row[j] = seen[j]
        latest[u, i] = row
    return book, latest


def trial(row, trace, rev, rounds):
    (grants, start, *laps), _ = row
    assert start == [121, 122] and grants[0] == 520 and len(laps) == 104
    right = S["allocations"]()[tuple(grants)]
    assert all(tuple(map(len, marks)) == (198, right) for _, marks in laps)
    words, marks = laps[0]
    book, latest = past(words, rev)
    stop = 7 if rounds == 2 else 8
    assert marks[0][:stop] == [121, 121, 123, 123, 123, 126, 126, 126][:stop]
    for j, value in enumerate(marks[0][:stop], 1):
        assert latest[19, 2 * j - 1] == [j, max(value - start[1], 0)]
    assert len(trace) == 14
    for j, (credit, pos, a, b) in enumerate(trace[: 3 * rounds], 1):
        assert (credit, pos) == (2 * j, 5 * j)
        assert sorted(book[3][pos - 2 : pos]) == [8, 10]
        assert latest[3, pos] == [max(a - start[0], 0), max(b - start[1], 0)]
    for j in range(rounds):
        at19, end = 2 + 3 * j, 15 * (j + 1)
        sent, at3 = via_eight(book, 19, 2 * at19 - 1, 3)
        assert at3 == end - 1 + rev
        assert latest[8, sent][0] == at19
        assert latest[3, end - 2][0] < at19 == latest[3, end][0]
        assert trace[end // 5 - 1][2] == start[0] + at19
        launch, target = (end, at19 + 2) if rounds == 2 else (end - 10, at19)
        _, got = via_eight(book, 3, launch, 19)
        assert got == 2 * target - 1 and book[19][:got].count(8) == target
    prefix = (
        S["event"](words, 19)[: 2 * stop - 1],
        marks[0][:stop],
        S["event"](words, 3)[: 15 * rounds],
        trace[: 3 * rounds],
    )
    return prefix, Q(21 * 198 + 55 * right, 24)


def construction(q, rounds, eps):
    z = (-1, 1) if rounds == 2 else (-2, 0, 2)
    a = [min(t, q * t) - 1 + eps for t in z]
    b = [max(t, q * t) + 1 - eps for t in z]
    assert all(x < y for x, y in zip(b, a[1:]))
    limit = 1 + (rounds - 1) * (q - 1)
    for rate in (1, q):
        for delays in (
            [rate * t - x for t, x in zip(z, a, strict=True)],
            [x - rate * t for x, t in zip(b, z, strict=True)],
        ):
            assert min(delays) == 1 - eps and max(delays) == limit - eps
            assert limit < max(delays) / min(delays) < limit + Q(1, 10**6)


def check():
    read = S["S"]["T"]["READ"]
    panels = read(HERE / "seven.json.gz", S["DIGEST"])
    snapshots = read(HERE / "news.json.gz", NEWS["DIGEST"])
    for rev, (key, *rows), (other, *traces) in zip(
        (False, True), panels, snapshots, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        assert len(rows) == len(traces) == 7
        for rounds, indices in ((2, range(7)), (3, (0, 5))):
            samples = [trial(rows[i], traces[i], rev, rounds) for i in indices]
            assert all(prefix == samples[0][0] for prefix, _ in samples)
            w = {v for _, v in samples}
            assert w == (
                {517, Q(4081, 8), Q(2013, 4)} if rounds == 2 else {517, Q(2013, 4)}
            )
            q2 = max(w) / min(w)
            lo, hi = Q(1013569, 10**6), Q(101357, 10**5)
            assert lo**2 < q2 == Q(188, 183) < hi**2
            for rate in (lo, hi):
                construction(rate, rounds, Q(1, 100000))
            print("reverse", rev, "rounds", rounds, "q squared", q2)
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
