"""Predict one actual payment, then replay all books and both passive marks."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "83f858bf08114fe22fb07e20a58e13c94a1cf2d3bbd76a6ef21c4c3cd64ecf8d"
ORDERS = ("FS", "FX", "YS", "YX")
TRIPLE = bytes(range(3))


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def first_gap(word, code):
    """H's only input is its own book and the receipt code for P."""
    groups = word.split(TRIPLE)
    return next(i for i, g in enumerate(groups[:-1]) if code not in g)


def forecast(word, n, doors, h, f, s):
    """From P's first n turns, before the control or the next issue."""
    blocks = (tuple(g) for _, g in groupby(word, lambda k: k < 3))
    stock = n
    for j in range(1, n + 1):
        outgoing, incoming = next(blocks), next(blocks)
        assert len(outgoing) == 3 and doors[0][outgoing[-1]] == h
        assert len(incoming) == len(set(incoming))
        sources = {doors[1][k - 3] for k in incoming}
        assert h in sources and sources <= {h, f, s}
        stock += len(incoming) - 3
        if j == n - 1:
            assert stock == 5
    assert stock == 3 + (f in sources) + (s in sources)
    return stock, sources


def replay(lab, chart, key):
    """The main run and control differ only after P's nth H receipt."""
    p, h, d, s, x, f, y = sites = lab["sites"]
    n, run = lab["n"], lab["runs"][key]
    stock = Counter(dict(zip(sites, (n, 321, 321, 1, 1, 1, 1), strict=True)))
    first = {f if key[0] == "F" else y, s if key[1] == "S" else x}
    grants = {22: first, n + 1: {s, x, f, y} - first}
    if key.endswith("+"):
        grants[n] = {p}
    hand = Counter({p: (chart[p][0].index(h) + 1) % 3})
    readers = (lab["w"], h)
    known, marks = [Counter(), Counter()], [[], []]
    counts, logs = Counter(), defaultdict(bytearray)
    lane = idle = t = 0
    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                k = hand[u]
                logs[u].append(k)
                hand[u] = (k + 1) % 3
                stock[u] -= 1
                v = chart[u][0][k]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for i in sorted(slots):
                u = chart[v][1][i]
                counts[v] += 1
                stock[v] += 1
                logs[v].append(3 + i)
                for j, reader in enumerate(readers):
                    seen = known[j]
                    seen[v] = counts[v] if v == reader else max(seen[v], seen[u])
                    if v == readers[1 - j]:
                        marks[1 - j].append(seen[v])
                if u == h and v == p:
                    t += 1
        if lane == h % 2 and t in grants:
            for u in grants.pop(t):
                stock[u] += 1
        lane = 1 - lane
        idle = 0 if paid else idle + 1
    assert not grants and stock[-1] == run["loss"]
    assert all(stock[u] == 1 for u in stock if u >= 0)
    assert {str(u): b.hex() for u, b in logs.items()} == run["words"]
    assert marks == run["marks"]
    return counts.total()


def audit(lab):
    chart = {int(k): v for k, v in lab["chart"].items()}
    p, h, d, s, x, f, y = lab["sites"]
    n, w = lab["n"], lab["w"]
    code = 3 + chart[h][1].index(p)
    assert w == chart[h][0][1]
    assert set(lab["runs"]) == {a + b for a in ORDERS for b in ("", "+")}
    total = sum(replay(lab, chart, key) for key in lab["runs"])
    for control in ("", "+"):
        runs = [lab["runs"][a + control] for a in ORDERS]
        books = [
            {int(u): bytes.fromhex(b) for u, b in r["words"].items()} for r in runs
        ]
        assert all(set(b) == set(chart) for b in books)
        # Check joint words of each whole arm, including the other payee D.
        for u in chart:
            a, b, c, e = (row[u] for row in books)
            if u in (f, y, d):
                assert a == b and c == e and a != c
            elif u in (s, x):
                assert a == c and b == e and a != b
            elif u not in (p, h):
                assert a == b == c == e
        assert len({b[p] for b in books}) == 4
        hs = [b[h] for b in books]
        gaps = [first_gap(word, code) for word in hs]
        for order, book, gap in zip(ORDERS, books, gaps, strict=True):
            stock, arrivals = forecast(book[p], n, chart[p], h, f, s)
            assert (f in arrivals) == ("F" in order)
            assert (s in arrivals) == ("S" in order)
            assert (gap > n) == (stock + bool(control) >= 4)
        assert gaps == ([n + 2] * 4 if control else [n + 1] * 3 + [n])
        assert hs[0] == hs[1] == hs[2]
        assert runs[0]["marks"] == runs[1]["marks"] == runs[2]["marks"]
        if control:
            assert hs[0] == hs[3] and runs[0]["marks"] == runs[3]["marks"]
        else:
            # Only the (n+1)st P receipt changes place in H's ordinary book.
            a, b = (word.split(TRIPLE) for word in (hs[0], hs[3]))
            assert a[:n] == b[:n] and a[n + 2 :] == b[n + 2 :]
            assert code in b[n + 1] and code not in a[n + 1]
            assert a[n].replace(bytes([code]), b"") == b[n]
            assert b[n + 1].replace(bytes([code]), b"") == a[n + 1]
            assert hs[0].count(code) == hs[3].count(code) == (186 if n == 29 else 185)
            diff = tuple(
                sum(x != y for x, y in zip(a, b, strict=True))
                for a, b in zip(runs[0]["marks"], runs[3]["marks"], strict=True)
            )
            assert diff == ((3, 1) if n == 29 else (1, 0))
    return h, n, total


def check():
    labs = archive()
    assert [(lab["sites"][1], lab["n"]) for lab in labs] == [
        (662999, 29),
        (1728345, 30),
    ]
    return tuple(audit(lab) for lab in labs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
