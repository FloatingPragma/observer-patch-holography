"""Withhold the free replies and the last 64 price differences on each branch."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "check.py"))
DIGEST = "c8ffe7ea8103d8b68d01eec0d84d43e68a625ff914926f4a60345523b7afcdde"


def savings(pair):
    before, after = pair
    assert before["jobs"] == after["jobs"]
    return tuple(
        old.count("1") - new.count("1")
        for old, new in zip(before["requests"], after["requests"], strict=True)
    )


def forecast(window, sites, chart):
    """Use the first turn jobs and first extra saving to set both phases."""
    p, h, s, t, x = sites
    start = next(g for g, pair in enumerate(window, 24) if savings(pair)[0] == 2)
    jobs = window[0][0]["jobs"]
    turns = {
        u: [chart[u][0][slot] for slot in bytes.fromhex(jobs[str(u)])] for u in (s, t)
    }
    price, paid, report = {}, {}, []
    # S's first double intake establishes that X has just paid it.
    # Each third later payment to X produces another return one intake later.
    visits = 0
    extra = False
    for g in range(24, 96):
        price[g] = (1 + int(g == start or extra), 1)
        extra = False
        if g >= start and x in turns[s][: price[g][0]]:
            visits += 1
            extra = visits % 3 == 0
        paid[g] = []
        for u, n in zip((s, t), price[g], strict=True):
            if p in turns[u][:n]:
                paid[g].append(u)
            turns[u] = turns[u][n:] + turns[u][:n]
        if price[g][0] == 2:
            assert s in paid[g]
            report.append(g + 1)
    return price, paid, report


def quote(chart, hand, balance, bid):
    """Rebuild the purchased jobs, crediting P and X in the order S then T."""
    posts = defaultdict(bytearray)
    for u, need in zip(hand, bid["requests"], strict=True):
        spare = balance[u]
        assert len(need) == 3
        for j, bit in enumerate(need):
            assert bit == str(int(spare == 0))
            spare += int(bit) - 1
            slot = (hand[u] + j) % 3
            v = chart[u][0][slot]
            assert v not in hand
            posts[u].append(slot)
            if v >= 0:
                posts[v].append(3 + chart[v][1].index(u))
        assert spare == 0
    assert {str(u): book.hex() for u, book in posts.items()} == bid["jobs"]


def verify(lab, row, offset, rates):
    p, h, s, t, x = lab["sites"]
    chart = {int(k): v for k, v in row["run"]["chart"].items()}
    predicted, paid, reports = forecast(rates[:8], lab["sites"], chart)
    # Replay all the original books and registrations from their openings.
    _, books = A["audit"](lab, row, offset)
    groups = books[p].split(bytes(range(3)))
    hand = {s: 0, t: offset}
    count = {s: 0, t: 0}
    arrows = {s: {}, t: {}}
    credit = 0
    for g in range(1, 96):
        incoming = [chart[p][1][slot - 3] for slot in groups[g]]
        assert incoming.count(h) == 1
        if g >= 24:
            pair = rates[g - 24]
            assert savings(pair) == predicted[g]
            assert sorted(incoming) == sorted([h] + paid[g])
            quote(chart, hand, {s: 0, t: 0}, pair[0])
        balance = {}
        for u, tag in ((s, "PS"), (t, "PT")):
            start = 2 * count[u]
            book = books[u]
            k = start
            while book[k] >= 3:
                k += 1
            intake = [chart[u][1][slot - 3] for slot in book[start:k]]
            assert intake == [p] or (u == s and intake == [x, p])
            n = balance[u] = len(intake)
            assert list(book[k : k + n]) == [(hand[u] + i) % 3 for i in range(n)]
            count[u] += n
            if u in incoming:
                home, peer = row["marks"][tag]
                r = credit + incoming.index(u) + 1
                j = home[r - 1]
                c = peer[j - 1]
                assert j == count[u] and c == credit < r
                if g >= 24 and (u == t or n == 2):
                    arrows[u][g] = (c, j, r)
            if g >= 24 and n == 2:
                assert g in arrows[s]
        if g >= 24:
            quote(chart, hand, balance, pair[1])
        for u, n in balance.items():
            hand[u] = (hand[u] + n) % 3
        credit += len(incoming)
    # Identify a genuinely new X report at H by its rise and verify the
    # contact that it carries back. No report stamps entered the forecast.
    out, home = row["marks"]["XH"]
    q = [0]
    last = 0
    seen = []
    for slot in books[h]:
        if slot < 3:
            continue
        source = chart[h][1][slot - 3]
        j = home[len(q) - 1]
        q.append(q[-1] + int(source == p))
        if 25 <= q[-1] <= 96 and j > last:
            assert source == p and q[-1] - q[out[j - 1]] == 3
            seen.append(q[-1])
        last = j
    assert seen == reports == [g + 1 for g in arrows[s]]
    a, b = arrows[s], arrows[t]
    assert len(a) == 9 and len(b) == 24
    assert all(j - i == 8 for i, j in zip(a, list(a)[1:]))
    assert all(j - i == 3 for i, j in zip(b, list(b)[1:]))
    first, last = min(a), max(a)
    inside = [g for g in b if first < g < last]
    # P receives each earlier return at or before issuing the later mark.
    assert a[first][2] <= b[inside[0]][0] and b[inside[-1]][2] <= a[last][0]
    assert len(inside) - 1 == 20
    nested = []
    for i in list(a)[:-1]:
        if i + 1 in b:
            chain = [a[i], b[i + 1], b[i + 4], b[i + 7], a[i + 8]]
            assert all(e[2] <= f[0] for e, f in zip(chain, chain[1:]))
            nested.append(i)
    assert len(nested) >= 2
    print(
        p,
        offset,
        "S",
        first,
        last,
        "T",
        inside[0],
        inside[-1],
        "inner cycles",
        len(inside) - 1,
        "nested",
        nested,
    )
    return a, b


def check():
    raw = decompress((HERE / "prices.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    original = decompress((HERE.parent / "books.json.gz").read_bytes())
    assert sha256(original).hexdigest() == A["DIGEST"]
    for lab, bids in zip(json.loads(original), json.loads(raw), strict=True):
        assert set(bids) == {"0", "1"}
        base = None
        for k in ("0", "1"):
            rates = bids[k]
            assert len(rates) == 72
            a, b = verify(lab, lab["runs"][k], int(k), rates)
            if base is None:
                base = a, b
            else:
                assert list(a) == list(base[0]) and set(b).isdisjoint(base[1])
                assert list(map(savings, rates)) == list(map(savings, bids["0"]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
