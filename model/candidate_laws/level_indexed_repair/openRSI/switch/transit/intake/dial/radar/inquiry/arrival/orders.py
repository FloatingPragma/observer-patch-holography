"""Test the first exact mark and the first actual onward dispatch under receiver changes."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "return_path.py"))
D, B, IDS = G["D"], G["B"], G["IDS"]
SHA = "56c13aeadfa31e4d654ca1cfd2d55204c72f1c4f8a2413b9398935297a567e76"


def trial(row, order, book, readings, relay, sponsor):
    pr, _, _, _, pulse, _, _, words, _ = row
    assert not pulse
    books = list(map(bytes.fromhex, words))
    slots = D["P"]["slots"](pr)[relay]
    v, u = IDS.index(relay), IDS.index(sponsor)
    # Decode the altered incoming slots into the original physical addresses.
    actual = bytes.fromhex(book)
    if tuple(slots) == tuple(order):
        assert actual == books[v]
    assert [x if x < 3 else 3 for x in actual] == [x if x < 3 else 3 for x in books[v]]
    books[v] = bytes(x if x < 3 else 3 + slots.index(order[x - 3]) for x in actual)
    paid = D["routes"](pr, books)
    t = G["Trial"](books, paid, B["replay"](paid))
    registered = {}
    for reg, marks in readings:
        for who, other, series in zip(reg, reg[::-1], marks, strict=True):
            x, y = IDS.index(who), IDS.index(other)
            assert series == G["reports"](t, y, x)[1:]
            registered[x, y] = [0] + series
    for a, b in ((u, v), (v, u)):
        cover = [0]
        for _, w, i in paid[b]:
            label = registered[w, a][bisect_left(paid[w], (i,))]
            cover.append(max(cover[-1], label))
        assert cover == G["reports"](t, a, b)
    assert len(registered) == 8
    return t, registered


def forecast(t, reg, order, relay, sponsor, second, counts):
    v, u = IDS.index(relay), IDS.index(sponsor)
    src, other, local = (3, 21, 19) if relay == 8 else (38, 10, 40)
    report = G["reports"](t, v, u)
    back = G["reports"](t, u, v)
    q = [(k, j) for j, k in enumerate(report) if j and k > report[j - 1]]
    assert len(q) in (38, 39)
    if len(q) == 39:
        assert back[-1] < q[-1][1]
    result = []
    for k, j in q[:38]:
        expected = {src: j - second, local: j - 2, other: j}
        gap = 4 + next(i for i, payer in enumerate(order) if expected[payer] == j)
        assert back[k + 3] < j
        assert bisect_left(back, j) == k + gap and back[k + gap] == j
        returns = []
        for c, w in enumerate(order, k + 4):
            r, p, i = t.paid[v][c - 1]
            assert IDS[p] == w and r == t.paid[v][k - 1][0] + c - k + 6
            assert reg[p, u][bisect_left(t.paid[p], (i,))] == expected[w]
            if expected[w] == j:
                (chain,) = G["paths"](t, u, j, v, c)
                assert len(chain) == 4
                returns.append(chain)
        if not second:
            early, late = returns
            assert early[0] == late[0]
            # The fork sends on the source arm first.
            diff = late[1][1] - early[1][1]
            assert diff == (1 if order.index(src) < order.index(other) else -1)
        (outward,) = G["paths"](t, v, k, u, j)
        assert len(outward) == 4 and len(returns) == 2 - second
        onward = t.paid[v][k - 1][0] + 13
        assert t.books[v][onward] == 0 and back[k + 6] == j
        y = IDS.index(local)
        (at,) = [
            n for n, (_, p, i) in enumerate(t.paid[y], 1) if p == v and i == onward
        ]
        assert at == (k + 6) // 3
        assert sum(x < 3 for x in t.books[v][:onward]) == k + 3
        assert reg[y, u][at - 1] < j == reg[y, u][at]
        result.append((k, j, outward[0][1], returns[0][0][1], onward, at))
        counts[second, gap] += 1
    return result


def check():
    raw = decompress((HERE / "orders.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    runs = iter(json.loads(raw))
    counts = Counter()
    shared = {}
    prices = B["prices"]()
    for index, row in enumerate(B["load"]()):
        pr, pair, hand, first, pulse, source, *_ = row
        if pulse:
            continue
        key = pr, tuple(pair), tuple(hand), first
        second = prices[key + (source,)]
        assert pair[second] == source
        relay, sponsor = (8, 40) if pair[0] == 10 else (23, 19)
        for order in permutations(sorted(D["P"]["slots"](pr)[relay])):
            i, actual, book, readings = next(runs)
            assert (i, tuple(actual)) == (index, order)
            t, reg = trial(row, order, book, readings, relay, sponsor)
            same = forecast(t, reg, order, relay, sponsor, second, counts)
            assert shared.setdefault(key, same) == same
    assert next(runs, None) is None and len(shared) == 20
    print(counts)
    assert counts == {
        (0, 4): 3040,
        (0, 5): 1520,
        (1, 4): 1520,
        (1, 5): 1520,
        (1, 6): 1520,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
