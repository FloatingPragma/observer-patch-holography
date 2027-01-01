"""Compare each inlet share with the payer's direct receipt count."""
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "intake_clock/clock.py"))
M, L, R = (G[key] for key in ("MEM", "LAB", "R"))
TRAIN = "d8cd44d287ccaa7e13bb3d5a08ba01023efd06c6a1c94be22f7fc713fda263ee"
A, B, C, U, V, Y, Z = SITES = tuple(G[k] for k in "ABCUVYZ")


def panels():
    for _, row in (M["read"](L["FILE"], G["DIGEST"]) +
                   M["read"](HERE.parent / "rate_error/trains.json.gz", TRAIN)):
        books, marks = R["decode"](row)
        yield books, [(Z, Y, marks)]
    for key, row in M["read"](R["FILE"], R["DIGEST"]):
        if key[0] == 5:
            continue
        books, marks = R["decode"](row)
        yield books, ([(U, B, marks)] if len(key) == 3 else
                      [(x, B, m) for x, m in zip((A, C, U), marks, strict=True)])


def width(seq):
    return max(seq) - min(seq)


def trace(x, books, incoming, rank, totals):
    q, credit, history = Counter(), {}, []
    for j, op in enumerate(books[x], 1):
        if op < 3:
            continue
        y, i = incoming[x, j]
        q[y] += 1
        credit[y] = c = rank[y, i][0]
        word = books[y]
        issues = [v for v in word if v < 3]
        first = issues.index(word[i-1]) + 1
        opening = next(k for k, v in enumerate(word) if v >= 3)
        d = i - c
        assert d == first + 3*(q[y]-1) and 0 <= opening + c - d <= 2
        history.append((q.copy(), credit.copy()))

    assert len(q) == 3
    totals["receipts"] += len(history)
    totals["length", len(history)] += 1
    totals["sum", width([3*sum(p.values())-sum(c.values())
                         for p, c in history if len(c) == 3])] += 1
    for y in q:
        (p, c), (r, t) = history[11], history[59]
        assert (r[y]-p[y], t[y]-c[y]) == (16, 48)
        w = width([3*p[y]-c[y] for p, c in history if y in c])
        assert w <= 2
        totals["width", w] += 1
        for z in q.keys() - {y}:
            assert width([3*p[y]-c[z] for p, c in history if y in c and z in c]) > 2
            totals["swaps"] += 1
        for n, ((p, c), (r, t)) in enumerate(zip(history, history[12:]), 1):
            if y in c:
                delta = r[y]-p[y], t[y]-c[y]
                assert abs(3*delta[0]-delta[1]) <= 2
                totals["windows"] += 1
                if delta != (4, 12):
                    totals["departures"] += 1
                    assert n >= 69
                    if n == 69:
                        assert x == Z
                        totals["first"] += 1
    return history


def check():
    totals = Counter()
    for books, pairs in panels():
        rank, sent = L["LEDGER"](books)
        incoming = {v: k for k, v in sent.items()}
        G["reports"](books, sent, pairs)
        traces = {x: trace(x, books, incoming, rank, totals) for x in SITES}
        for a, b, m in pairs:
            for x, y, marks in ((a, b, m[0]), (b, a, m[1])):
                assert marks[59]-marks[11] == 48
                totals["long"] += 1
                for (_, c), stamp in zip(traces[x], marks, strict=True):
                    if y in c:
                        assert stamp >= c[y]
                        totals["paired"] += 1
                        totals["ahead"] += stamp > c[y]
    assert [totals["length", k] for k in (60, 72, 86, 87, 88)] == [126, 28, 12, 40, 4]
    assert [totals["sum", k] for k in range(4)] == [30, 60, 115, 5]
    assert [totals["width", k] for k in range(3)] == [316, 284, 30]
    assert (totals["windows"], totals["departures"], totals["first"]) == (35102, 138, 2)
    assert (totals["paired"], totals["ahead"], totals["long"]) == (4059, 43, 68)
    assert (totals["receipts"], totals["swaps"]) == (14440, 1260)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
