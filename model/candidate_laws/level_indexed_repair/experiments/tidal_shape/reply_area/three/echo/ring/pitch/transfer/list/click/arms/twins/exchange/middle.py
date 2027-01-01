"""Receipt thresholds, actual issue positions and first news in a single continuing trial."""

from collections import Counter, defaultdict, deque
from bisect import bisect_left
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

L = run_path(str(Path(__file__).resolve().with_name("limit.py")))
S, U = L["S"], L["U"]
P = S["P"]


def latest(pr, raw):
    books = list(map(bytes.fromhex, raw))
    slots = P["slots"](pr)
    sent = defaultdict(deque)
    loc = [0] * 8
    last = [[0, 0] for _ in U]
    count = [0] * 8
    out = {40: [], 19: []}
    while True:
        was = sum(loc)
        for i, u in enumerate(U):
            while loc[i] < len(books[i]):
                x = books[i][loc[i]]
                if x < 3:
                    v = P["NEAR"][i][x]
                    count[i] += 1
                    if u in out:
                        assert x == (count[i] - 1) % 3
                        if v != 42:
                            assert x == 2
                            last[i][int(u == 40)] = count[i] // 3
                    if v != 42:
                        sent[u, v].append(tuple(last[i]))
                else:
                    q = sent[slots[u][x - 3], u]
                    if not q:
                        break
                    last[i] = list(map(max, last[i], q.popleft()))
                    if u in out:
                        assert count[i] % 3 == 0
                        out[u].append((count[i] // 3, last[i][int(u == 19)]))
                loc[i] += 1
        if was == sum(loc):
            break
    assert not any(sent.values()) and loc == list(map(len, books))
    return out


def span(times):
    return times[1] - times[0], times[2] - times[1]


def crossings(middles=(102,)):
    menu, _ = L["D"]["read"]("fresh")
    for gi, g in enumerate(L["read"]()):
        for i, k, op, log, raw, marks, bills in g:
            W, V = S["arm_of"](menu[i][3])
            home = 40 if W == 10 else 19
            d = S["sample"](bytes.fromhex(raw[U.index(W)]), W, 90)
            out = latest(gi >= 2, raw)
            for j, u in enumerate((40, 19)):
                r = out[u]
                s = out[59 - u]
                # Every foreign report must agree with the last reachable working issue.
                st = [x for x, y in s]
                assert marks[j] == [bisect_left(st, y) for _, y in r]
                for n in middles:
                    ns = (70, n, 110)
                    notices = [
                        next(n for n, x in enumerate(marks[j], 1) if x >= q) for q in ns
                    ]
                    dates = [r[number - 1][0] for number in notices]
                    sent = [s[number - 1][0] for number in ns]
                    hi = [r[number - 1][1] for number in notices]
                    ext = tuple(x - y for x, y in zip(hi, sent))
                    assert min(ext) >= 1
                    actual = [marks[j][m - 1] for m in notices]
                    lo = tuple(st[a - 1] + 1 - x for a, x in zip(actual, sent))
                    yield (
                        n,
                        d,
                        home == u,
                        sent,
                        notices,
                        dates,
                        ext,
                        actual,
                        (gi, i, k, op, u),
                        lo,
                    )


def residual(sent, dates):
    # A constant origin and a constant rate between clocks can be eliminated.
    a, b = span(sent)
    c, d = span(dates)
    assert min(a, b, c, d) > 0
    return abs(Fraction(c * b - d * a, a + b))


def best(sent, dates, lo, hi):
    return min(
        residual([x + y for x, y in zip(sent, off)], dates)
        for off in product(*(range(number, h + 1) for number, h in zip(lo, hi)))
    )


def check():
    # Keep the original comparison. Scan the other middle thresholds
    # retrospectively, skipping repeated observations of the same notice.
    by_middle = defaultdict(Counter)
    excluded = defaultdict(set)
    coarse = defaultdict(set)
    tested = Counter()
    for n, d, reader, sent, notices, dates, hi, actual, key, lo in crossings(
        range(71, 110)
    ):
        assert all(x <= y for x, y in zip(lo, hi))
        assert sent[-1] - sent[0] == dates[-1] - dates[0] == 79
        if len(set(notices)) < 3:
            assert n in (71, 109)
            continue
        tested[n] += 1
        exact = best(sent, dates, lo, hi)
        if exact:
            excluded[n].add(key)
        if n not in (79, 102, 104):
            continue
        threshold = best(sent, dates, (1, 1, 1), hi)
        by_middle[n][exact, threshold] += 1
        if threshold:
            coarse[n].add(key)
        if n == 102:
            assert exact == int(reader and d == 3)
            assert threshold == int(reader and d == 3 and hi == (1, 1, 1))
            assert span(notices) == ((33, 7) if hi == (1, 4, 1) else (32, 8))
        if n == 79:
            assert exact == int(reader == (d == 3))
    assert tested == {n: {71: 248, 109: 392}.get(n, 512) for n in range(71, 110)}
    assert by_middle[102] == {(0, 0): 384, (1, 0): 72, (1, 1): 56}
    assert by_middle[79] == {(0, 0): 256, (1, 0): 56, (1, 1): 200}
    assert by_middle[104] == {(0, 0): 288, (1, 0): 72, (1, 1): 56, (2, 0): 96}
    assert len({key[:-1] for key in excluded[79]}) == 256
    assert coarse[79].isdisjoint(coarse[102])
    assert coarse[79] | coarse[102] == excluded[79]
    union = set.union(*excluded.values())
    assert len(union) == 352 and union == excluded[79] | excluded[104]
    for n in (102, 79, 104):
        print("Middle", n, "minimum ranges with actual mark and threshold only")
        for (exact, threshold), count in sorted(by_middle[n].items()):
            print(exact, threshold, count)
    print("At least one positive bound", len(union), "directions")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
