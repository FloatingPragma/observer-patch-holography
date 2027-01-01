"""How far can a local purchase predict interval order without the grant log?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "spans.py"))
G = run_path(str(HERE / "gaps.py"))
F = run_path(str(HERE / "spread.py"))
B = S["B"]
CROSS, BACK = S["CROSS"], S["BACK"]
BOTH40 = (0, -1, 0, -1)
BOTH23 = (-1, 0, -1, 0)


def read(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def prediction(n, length, cost):
    # The bill sees at most six units of surplus. An empty bill gives
    # only a lower bound. This suffices in every saturated case.
    t = length - 9 - 6 * n - cost
    early = length == 19 + 6 * n
    if t == 1:
        return BACK
    if t == 2 or (early and t >= 8):
        return BOTH40
    if t == 3:
        return BOTH23
    if early and t in (6, 7):
        return BACK
    if early and t == 5:
        return (-1, 1, 0, -1)
    return CROSS


def representative(n, a, b, books, k, cut):
    e = 8 + 3 * n
    for tick, before, _, stock, log, view in S["visits"](books, k, 60):
        if tick == 22 + 8 * n:
            assert before < e - 1 == view[38][38] and stock[38] == 2
            stock[38] += a
        if before < e <= view[38][38]:
            assert tick == (24 if a >= 2 else 26) + 8 * n
            assert view[38][38] == e
            stock[38] += b
            assert stock[38] - 1 == a + b + 1 - min(a, 2)
        if tick == (25 if a >= 2 else 27) + 8 * n:
            assert len(log[38]) == cut
        if a + b >= 14 and tick >= 26 + 8 * n and tick % 2 == 0:
            # Every remaining visit up to both endpoints can pay in full.
            assert stock[38] >= 4
        if view[23][23] >= 26 + 6 * n and view[40][40] >= 9 + 2 * n:
            assert tick <= 37 + 8 * n
            return
    raise AssertionError("unreached endpoint")


def ancestors(books, p, k, s, r):
    # Include each start, then every entry ordered before it by a match
    # or local order. No funding notices or purchases are in this alphabet.
    through = [-1] * len(books)
    todo = [(4, p[4][s - 1][0]), (7, p[7][r - 1][0])]
    while todo:
        u, pos = todo.pop()
        if pos <= through[u]:
            continue
        todo.extend((v, i) for j, v, i in p[u] if through[u] < j <= pos)
        through[u] = pos
    out = []
    for u, pos in enumerate(through):
        wires = [x for x in p[u] if x[0] <= pos]
        out.append((books[u][: pos + 1], wires, k[u][: len(wires) + 1]))
    return out


def score(row, stats, pasts):
    n, a, b, cuts, words, (y, x), (length, bill, pages) = row
    books = list(map(bytes.fromhex, words))
    p = S["D"]["routes"](True, books)
    k = B["replay"](p)
    s, r, e = 23 + 6 * n, 8 + 2 * n, 8 + 3 * n
    assert cuts == [[t, t, p[3][t - 1][0] + 1, d] for t, d in ((e - 1, a), (e, b))]
    assert y == [z[4] for z in k[7][1:]] and x == [z[7] for z in k[4][1:]]
    assert p[3][e - 1][0] < length <= p[3][e][0]
    assert length == 14 + 6 * n + min(a, 2) + min(3, a + b + 1 - min(a, 2))
    door = (2 + length - e) % 3
    assert pages == {
        "38": bytes((door + i) % 3 for i in range(6)).hex(),
        "21": "0303",
        "23": "0404",
    }
    cost = sum(bill)
    assert bill == [0] * (6 - cost) + [1] * cost
    assert cost == max(0, length - 9 - 6 * n - a - b)
    actual = (x[s - 1] - r, y[r - 1] - s, x[s + 2] - r - 1, y[r] - s - 3)
    assert prediction(n, length, cost) == actual
    if a + b >= 5:
        # The original cut is in the history of both openings. The
        # diagnostic job on a separate copy need not be delivered in time.
        assert min(k[4][s][3], k[7][r][3]) >= e + 1
        early = cuts[1][2] == 16 + 6 * n
        assert early == (a >= 2)
        if early:
            assert (books[3][22 + 6 * n] == 0) == (a + b >= 6)
        assert (x[s - 1] >= r) == (early and books[3][22 + 6 * n] == 0)
        if early:
            # 38's issue at 23+6n goes to 23 before both intervals,
            # or it is a receipt whose credit both readers have reached.
            at = 22 + 6 * n
            if books[3][at] == 0:
                (src,) = [
                    c for c, (_, u, i) in enumerate(p[4], 1) if u == 3 and i == at
                ]
                assert src < s and y[r - 1] >= src
            else:
                assert p[3][e + 1][0] == at and min(k[4][s][3], k[7][r][3]) >= e + 2
        if n >= 2 and actual == BACK:
            G["check"](books, p, n)
        payers = tuple(B["ids"][v] for _, v, _ in p[4][s - 1 : s + 1])
        assert y[r] >= s + 1
        assert {
            (10, 40): CROSS,
            (38, 10): (-1, 1, 0, -1),
            (40, 10): BACK,
            (40, 38): BOTH40,
        }[payers] == actual
        if early and a + b >= 6:
            assert p[4][s][0] == p[4][s - 1][0] + 1
            past = ancestors(books, p, k, s, r)
            assert past == pasts.setdefault(n, past)
        z = F["brackets"](p, books[7])
        assert F["limit"](z, n, early, True, True) == 2.5
        F["periods"](z, books[7], n, early, True, True, full=False)
        stats[actual] += 1
    elif a + b == 3:
        assert (
            tuple(B["ids"][v] for _, v, _ in p[4][s - 1 : s + 1]) == (10, 40)
            and actual == BOTH23
        )
    if n in (0, 1):
        representative(n, a, b, books, k, length)
    return actual


def check():
    rows = read(
        "bill.json.gz",
        "0dac94f67a35b89b2ee55521defb176265fa767298155b2260935a23f74002db",
    )
    assert [r[:3] for r in rows] == [
        [n, a, t - a]
        for n in (*S["SHIFT"], 61, 100)
        for t in (5, 6, 7)
        for a in range(t + 1)
    ]
    panel = read(
        "threshold.json.gz",
        "aab7e0ff217073e88d25a91901820f58bd4186757efcc1144cc062078dbda279",
    )
    bills = read(
        "meter.json.gz",
        "0644065265e3ebb0ceffca59f268013ae5dc3fb2386f167c901168f73c4bc861",
    )
    assert [r[:3] for r in panel] == [
        [n, a, t - a]
        for n in (0, 1, 3, 17)
        for t in (*range(15), 24, 65)
        for a in sorted({0, min(1, t), min(2, t), t})
    ]
    trials = {tuple(r[:3]): r for r in rows}
    for r, job in zip(panel, bills, strict=True):
        entry = [*r, job]
        assert trials.setdefault(tuple(r[:3]), entry) == entry
    assert len({tuple(r[4]) for (_, a, b), r in trials.items() if a + b >= 5}) == 216
    print("Six orders", F["panel"]())
    pasts = {}
    outcomes = {}
    stats = Counter()
    for (n, a, b), row in trials.items():
        actual = score(row, stats, pasts)
        # Passive ambiguity through the first distinguishing issue.
        if a == 2 and a + b in (6, 8):
            outcomes[n, a + b] = (bytes.fromhex(row[4][3])[: 23 + 6 * n], actual)
    for n in (0, 1, 3, 17):
        w, lo = outcomes[n, 6]
        z, hi = outcomes[n, 8]
        assert w == z and lo == BACK and hi == BOTH40
    assert len(trials) == 434 and sum(stats.values()) == 378
    print(
        "Distinct preparations",
        len(trials),
        "at least five grants",
        sum(stats.values()),
        stats,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
