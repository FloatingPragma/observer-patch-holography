"""Compare two returns at 8 on the release and control from LEDGER.md."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "read.py"))
R = B["R"]
IDS = B["ids"]
PAIRS = tuple(product((8, 38, 10, 40), (19, 21, 23, 3)))
SHA = "ab5dcce9408e032c295cedc49370b8878a22fc246d8cff154d7f87daebf59659"


def common(a, b):
    return next(
        (i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b))
    )


def limits(books, paid, known, pair):
    # The grant after 38:11 is part of 38's next entry.
    end = list(map(common, *books))
    end[IDS.index(38)] = min(end[IDS.index(38)], 11)
    for owner, other in (pair, pair[::-1]):
        u, v = map(IDS.index, (owner, other))
        for k, (r, _, _) in enumerate(paid[0][u], 1):
            if r >= end[u]:
                break
            if known[0][u][k][v] != known[1][u][k][v]:
                end[u] = r
                break
    return end


def native(A, dose, rev, pair):
    base = A["A"]["R"]["A"]["apparatus"](False)
    a, idx = A["A"]["R"]["SWAP"](base, *pair)
    assert idx[pair[0]] == 0 and idx[pair[1]] == a.bea
    assert all(a.address(idx[w]) == base.address(w) for w in IDS)
    b = A["prepare"](a, idx, (0, 0, 0, 2, 0, 0, 0, 1), (21, 38), 21, rev)
    x, y, p = map(int, (idx[40], idx[19], idx[38]))
    fund = A["A"]["FUND"]
    r = A["N"]["reserve"](b, {x: 600, y: 600, **({p: dose} if dose else {})})
    fund(r, {x: 600}, limit=1 + int(r.progress[0]) % 2, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y]
    fund(r, {y: 600}, limit=1, reverse=rev)
    steps = 2
    while len(r.words(p)) < 11:
        r.advance(limit=1, reverse=rev)
        steps += 1
        assert steps < 100
    assert len(r.words(p)) == 11 and r.words(p)[10] == 0
    fund(r, {p: dose} if dose else {}, limit=320 - steps, reverse=rev)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    books = [r.words(idx[w]).tobytes() for w in IDS]
    marks = [
        r.front[k, : int(r.credit[idx[owner]])].tolist() for k, owner in enumerate(pair)
    ]
    return books, marks, [list(r.journal(idx[w])) for w in IDS]


def verify(clocks, paid, caps, delay):
    for trial, routes in zip(clocks, paid, strict=True):
        for u, row in enumerate(trial):
            assert all(x < y for x, y in zip(row, row[1:]))
            assert all(row[j] - trial[v][i] == delay for j, v, i in routes[u])
    for u, k in enumerate(caps):
        assert clocks[0][u][:k] == clocks[1][u][:k]


def joint(books, paid, caps):
    # The sponsor issue dates seed the construction and may move.
    clocks = [
        R["witness"](b, p, 100, 1, lead=2500) for b, p in zip(books, paid, strict=True)
    ]
    for _ in range(50):
        old = [[line[:] for line in t] for t in clocks]
        for t, routes in zip(clocks, paid, strict=True):
            for u, line in enumerate(t):
                for j in range(1, len(line)):
                    line[j] = max(line[j], line[j - 1] + 1)
                for j, v, i in routes[u]:
                    t[v][i] = max(t[v][i], line[j] - 100)
                    line[j] = t[v][i] + 100
        for u, k in enumerate(caps):
            a, b = (t[u] for t in clocks)
            a[:k] = b[:k] = list(map(max, a[:k], b[:k]))
        if clocks == old:
            verify(clocks, paid, caps, 100)
            return clocks
    raise AssertionError("Missing positive timing witness")


def returns(paid):
    # The checked contacts count from one. The route arrays count from zero.
    assert (12, 1, 30) in paid[6] and (41, 1, 31) in paid[0]

    def where(w, s):
        (at,) = [
            (r + 1, k)
            for k, (r, v, i) in enumerate(paid[1], 1)
            if v == w and i == s - 1
        ]
        return at

    return where(6, 20), where(0, 55)


def register(A, pair, dose):
    first = native(A, dose, False, pair)
    assert first == native(A, dose, True, pair)
    b, marks, journal = first
    paid = B["D"]["routes"](False, b)
    known = B["replay"](paid)
    for side, owner in enumerate(pair):
        u, v = map(IDS.index, (owner, pair[1 - side]))
        assert marks[side] == [row[v] for row in known[u][1:]]
    return first


def control(A, expect):
    # Make predictions fixed by the original zero- and three-unit runs.
    for n in (1, 2):
        b, m, _ = register(A, (8, 19), n)
        c, o, _ = register(A, (10, 3), n)
        assert b == c
        predicted19 = m[1][6] - 19
        predicted3 = o[1][8] - 9
        assert (predicted19, predicted3) == (n - 1, 1)
        answer = returns(B["D"]["routes"](False, b))
        assert answer == expect[predicted3]
        assert (answer == expect[predicted19]) == (n == 2)
        print(
            "Extra grants, marks at 19 and 3, returns at 8", n, m[1][6], o[1][8], answer
        )


def check(A=None):
    raw = decompress((HERE / "wait.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    rows = json.loads(raw)
    books = [list(map(bytes.fromhex, b)) for b, _ in rows]
    paid = [B["D"]["routes"](False, b) for b in books]
    known = [B["replay"](p) for p in paid]
    expect = [((45, 23), (41, 21)), ((43, 22), (44, 23))]
    assert [returns(p) for p in paid] == expect
    for (_, reports), marks, p in zip(rows, known, paid, strict=True):
        assert reports == [
            [row[0] for row in marks[7][1:]],
            [row[7] for row in marks[0][1:]],
        ]
        # The extra grant enters worker 38's book at entry 12. Its
        # causal future reaches the three readers by the stated entries.
        reach = R["first"](p, 3, 11)
        assert [reach[i] + 1 for i in (1, 6, 0)] == [30, 13, 42]
    assert [k[0][7][1] for k in known] == [19, 20]
    assert [k[6][9][5] for k in known] == [9, 10]
    assert [k[5][8][4] for k in known] == [17, 18]

    # Registering 3 with any of the four even workers reveals a
    # different carried mark by entry 19. Unregistered marks are private.
    for u in (8, 38, 10, 40):
        assert limits(books, paid, known, (u, 3))[IDS.index(3)] < 19
    caps = []
    fits = set()
    for pair in PAIRS:
        side = limits(books, paid, known, pair)
        if A:
            tests = [register(A, pair, n) for n in (0, 3)]
            assert [b for b, _, _ in tests] == books
            same = [
                common(a, b) - 1 for a, b in zip(tests[0][2], tests[1][2], strict=True)
            ]
            assert same == side, (pair, same, side)
        caps.append(side)
        if side[1] >= 32 and side[6] >= 20 and side[0] >= 55:
            # The common-prefix intervals and the two-way delay
            # contrast cannot both agree because the returns reverse.
            continue
        joint(books, paid, side)
        fits.add(pair)
    assert fits == {(8, 19), (38, 19), (10, 19), (8, 3), (38, 3), (10, 3), (40, 3)}
    print("Compatible registrations", sorted(fits))
    pooled = list(map(min, zip(*caps, strict=True)))
    times = joint(books, paid, pooled)
    # With all marks pooled, both signs of the change in 23's wait
    # are possible. Keep all other dates fixed in the same units.
    for shift in (-1, 0, 1):
        clocks = [[[2 * x for x in row] for row in t] for t in times]
        clocks[1][4][33] += shift
        clocks[1][7][41] += shift
        verify(clocks, paid, pooled, 200)
        assert [t[4][32 + i] - t[4][26] for i, t in enumerate(clocks)] == [
            11998,
            11998 + shift,
        ]
    if A:
        control(A, expect)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. Pass --native to repeat registrations.")
    check(run_path(str(HERE / "acquire.py")) if sys.argv[1:] else None)
