"""Compare 31 relayed marks on the first exposures of two 1486 preparations."""

from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fronts.py"))
P = run_path(str(HERE.parent / "past_93.py"))
ROUTE = (40, 23, 10, 3, 8, 19)
PULSES = range(1, 92, 3)


def relay(books, raw, route, i, rev):
    """From receipt i follow the next issue on each link, matched by ordinal."""
    pos = 2 * (i - 1)
    assert books[route[0]][pos] > 0
    segments = []
    for u, v in pairwise(route):
        send = books[u].index(-v, pos + 1)
        if route == ROUTE:
            # Include the entire incoming group, even receipts preceding this mark.
            start = pos
            while start and books[u][start - 1] > 0:
                start -= 1
            end = pos + 1
            while end < len(books[u]) and books[u][end] > 0:
                end += 1
            group = tuple(books[u][start:end])
            expected = {
                40: (23,),
                23: (10, 40),
                10: (3, 23),
                3: (8, 10),
                8: (3,) if i % 6 == 1 else (3, 21),
            }
            assert group == (expected[u][::-1] if rev else expected[u])
            assert end <= send and all(k <= 0 for k in books[u][end : send + 1])
        segments.append(raw[u][pos : send + 1])
        rank = books[u][: send + 1].count(-v)
        arrivals = [j for j, src in enumerate(books[v]) if src == u]
        pos = arrivals[rank - 1]
        assert P["link"](books, u, send + 1, v, pos + 1)
    assert pos % 2 == 0
    return pos // 2 + 1, tuple(segments)


def equal_rates(f):
    """A common-unit dating of the observed receipt order with constant delays."""
    t = [[i + k for i, k in enumerate(marks)] for marks in f]
    t[1][1] = 0
    for side, dates in enumerate(t):
        assert all(a < b for a, b in pairwise(dates[1:]))
        for i, j in enumerate(f[side]):
            if j:
                assert t[1 - side][j] < dates[i]
    assert all(t[0][i + 1] - t[1][i] == 3 for i in PULSES)


def trial(row, rev):
    grants, start, *laps = row
    assert len(laps) == 3
    x = grants[1]
    assert grants == [3, x, 10, 1040 - x]
    words, marks = laps[0]
    f = [[0] + m for m in F["clip"](marks, start)]
    assert f == P["fronts"](words, rev)
    assert [len(a) - 1 for a in f] == ([132, 180] if x == 312 else [180, 132])
    equal_rates(f)
    raw = {u: bytes.fromhex(w) for u, w in zip(P["D"], words, strict=True)}
    books = P["decode"](words, rev)
    for u, v in ((19, 8), (40, 23)):
        assert set(books[u][::2]) == {v} and max(books[u][1::2]) <= 0
    outgoing, reply = [], []
    for i in PULSES:
        j, a = relay(books, raw, ROUTE, i, rev)
        k, b = relay(books, raw, ROUTE[::-1], j, rev)
        assert len(a[0]) == len(b[0]) == 2
        assert j == i + 1 and f[0][j - 1] < i == f[0][j]
        assert k == i + 2 + (i % 6 == 4) and f[1][k - 1] < j == f[1][k]
        assert k <= i + 3
        outgoing.append(a)
        reply.append(b)
    assert len(set(outgoing)) == (1 if rev else 2)
    assert len(set(reply)) == 2
    assert len(set(outgoing[::2])) == len(set(reply[::2])) == 1
    return outgoing, reply


def bound(n, splits):
    """Average the inequalities for C times the two minimum delays."""
    q = Q(15, 11)
    left = right = 0
    for r, p in splits:
        assert r + p == n - 1
        left += q ** (-p)
        right += q ** (-r)
    assert left == right
    return len(splits) / left


def check():
    samples = 0
    for key, *rows in F["read"]():
        if key[3] != 0:
            continue
        rev = key[0]
        a, b = rows[3], rows[7]
        assert a[0][1] == 312 and b[0][1] == 728 and a[1] == b[1]
        past = P["common_past"](a[2][0], b[2][0], rev)
        assert len(past[19]) == len(past[40]) == 186
        assert all(x[:93] == y[:93] for x, y in zip(a[2][1], b[2][1], strict=True))
        assert trial(a, rev) == trial(b, rev)
        samples += 2
        print("reversed priority", rev, "31 routed marks in each exposure")
    assert samples == 4
    all_routes = bound(len(PULSES), [(15, 15)])
    same_words = bound(len(PULSES[::2]), [(7, 8), (8, 7)])
    assert all_routes > Q(10482, 100) and same_words > Q(1011, 100)
    q = Q(15, 11)
    assert all_routes == q**15 and same_words == 2 * q**8 / (1 + q)
    for s in [q + Q(1, 2**k) for k in (3, 9, 17)]:
        dm = [s ** max(0, j - 15) for j in range(31)]
        dp = [q * s ** max(0, 15 - j) for j in range(31)]
        assert max(dm) / min(dm) == max(dp) / min(dp) == s**15
        for (m, u), (p, v) in zip(pairwise(dm), pairwise(dp), strict=True):
            b = (q * (u - m) - (v - p)) / (q - 1)
            a = b - u + m
            assert a > 0 and b > max(u, v) and b - q * a == v - p
    print("strict spread factors, all and matching", all_routes, same_words)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
