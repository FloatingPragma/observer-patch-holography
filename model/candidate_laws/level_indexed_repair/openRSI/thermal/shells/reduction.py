"""Least delayed grant at 3 that changes both endpoint histories by 31m."""

from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "warning.py"))
P = run_path(str(HERE.parent / "past_93.py"))
ROUTE = (19, 8, 21, 38, 23, 40)


def start(rev, x, y):
    # Count only advances since this opening. Prior marks clip to zero.
    opening = (
        [0, 0],
        [[0, 0]] * 8,
        W["R"]["S"]["START"][0],
        1,
        [i % 2 for i in W["D"]],
    )
    return W["Replay"](opening, rev, 3, x, 10, y)


def cycle(rev):
    low = start(rev, 40, 40).run(36)
    high = start(rev, 60, 60).run(62)
    assert all(low.full.values()) and all(high.full.values())
    assert low.peak == {3: 30, 10: 28} and high.peak == {3: 50, 10: 48}
    assert (low.lane, low.hand, low.stock) == (high.lane, high.hand, high.stock)
    assert all(high.known[u] == [x + 6 for x in low.known[u]] for u in W["D"])
    for a, b in zip(low.raw, high.raw, strict=True):
        assert len(a) == 8 and len(b) == 14 and b[:8] == a
    assert (low.words[3].count(0), high.words[3].count(0)) == (18, 31)
    for u, door in ((21, 1), (38, 0)):
        assert high.words[u].count(door) - low.words[u].count(door) == 3


def short(rev, m, x, y):
    r = start(rev, x, y)
    for _ in range(200):
        if min(map(len, r.raw)) >= 14 + m:
            break
        r.step()
    else:
        raise AssertionError("Missing receipts")
    assert r.full[3 if x == 120 else 10]
    assert r.words[3].count(0) < 36 + 5 * m
    assert all(min(row[8:]) > 0 for row in r.raw)
    return r


def relay(r, late):
    # Follow receipt 14 at 19 via the first onward payment at each relay.
    w = P["decode"](r.report()[0], r.rev)
    pos = 26
    assert sum(v > 0 for v in w[19][: pos + 1]) == 14 and w[19][pos] == 8
    payments = []
    for u, v in pairwise(ROUTE):
        send = w[u].index(-v, pos + 1)
        n = w[u][: send + 1].count(-v)
        payments.append(n)
        pos = [i for i, payer in enumerate(w[v]) if payer == u][n - 1]
    arrival = 17 if late else 15
    assert payments == [5, 14, 7, 7 + late, arrival]
    assert sum(v > 0 for v in w[40][: pos + 1]) == arrival
    assert r.raw[1].index(14) + 1 == arrival


def first(a, b, shift):
    return tuple(
        next((shift + i for i, (x, y) in enumerate(zip(s, t), 1) if x != y), None)
        for s, t in zip(a.raw, b.raw, strict=True)
    )


def check():
    for rev in (False, True):
        cycle(rev)
        for m in range(1, 5):
            small = 40 + 4 * m
            shift = 6 * (5 * m - 2)
            b = short(rev, m, 120, small)
            last = None
            for d in range(15):
                assert small - d >= 30 and 1080 - 204 * m - d >= 120
                a = short(rev, m, small - d, 120)
                dates = first(a, b, shift)
                if m == 4 and d in (9, 10):
                    relay(a, d == 10)
                    relay(b, False)
                if all(i is not None and i <= 31 * m for i in dates):
                    break
                last = dates
            assert d == (10, 14, 9, 10)[m - 1]
            assert last == ((31, 33), (61, 63), (94, 93), (124, 126))[m - 1]
            assert dates == ((31, 31), (61, 61), (93, 93), (124, 123))[m - 1]
            if m == 2:
                assert a.raw[1][13] == b.raw[1][13] and shift + 14 == 62
            print("reverse", rev, "m", m, "minimum", d, "first", dates, "control", last)
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
