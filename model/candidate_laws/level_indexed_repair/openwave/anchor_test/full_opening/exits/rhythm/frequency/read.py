"""Reconstruct every bill, change at 11 and direct arrival at 18."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, accumulate
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
X = R["X"]
D = R["D"]
P = ((), (34,), (37,), (34, 37), (37, 34), (34, 34), (37, 37))
TARGET = (
    ((), ()),
    ((23,), (7,)),
    ((8,), (1,)),
    ((8, 23), (1, 7)),
    ((8, 23), (1, 7)),
    ((8,), (1,)),
    ((24,), (6,)),
)
V = range(38)


def archive():
    data = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "3603f2e578edb61a75d04caca3765184d3a7bb2835e346041deb010a573e2bc7"
    )
    return json.loads(data)


def trials():
    for p in P:
        for a, b in ((240, 240), (402, 240), (240, 402)):
            yield p, a, b
    for u in V:
        if u not in (34, 37):
            for p in P[:3]:
                yield (u,) + p, 240, 240


def price(h):
    """Minimum bids through two. A held job uses only the probe receipts."""

    def release(h, u):
        h = h.copy()
        route = []
        while u != 38:
            d = h[u]
            h[u] = (d + 1) % 3
            u = D[u][d]
            route.append(u)
        return h, route

    for count in range(3):
        for bids in combinations_with_replacement(V, count):
            start = h
            for u in bids:
                start = release(start, u)[0]
            _, route = release(start, 26)
            if route.count(13) >= 3 and route.count(16) >= 3:
                return 2 - count
    return None


def replay(h, s, lane, one, zero, trigger, pages):
    # Each nonzero loaded source pays all available surplus up to three.
    h = h.copy()
    stock = [0] * 38
    stock[1] = one
    credits = 0
    loaded = False
    out = [bytearray() for _ in V]
    while any(stock):
        incoming = {}
        for u in range(lane, 38, 2):
            for _ in range(min(stock[u], 3)):
                d = h[u]
                stock[u] -= 1
                h[u] = (d + 1) % 3
                out[u].append(248 + d)
                v = D[u][d]
                if v < 38:
                    incoming.setdefault(v, set()).add(u)
        for v, payers in incoming.items():
            stock[v] += len(payers)
            out[v].extend(251 + j for j, u in enumerate(s[v]) if u in payers)
        credits += len(incoming.get(0, ()))
        if credits >= 2 and not loaded:
            assert trigger == credits
            stock[0] += zero
            loaded = True
        lane ^= 1
    assert loaded and pages == {str(v): x.hex() for v, x in enumerate(out) if x}
    return h, lane


def measuring(pages, s, reports):
    w = bytes.fromhex(pages["11"])
    signs = "".join("+" if x >= 251 else str(x - 248) for x in w)
    receiver = bytes.fromhex(pages["18"])
    direct = 251 + s[18].index(11)
    assert D[11][1] == 18
    issues = [i + 1 for i, x in enumerate(w) if x == 249]
    takes = [i + 1 for i, x in enumerate(receiver) if x == direct]
    issue_count = list(accumulate((x < 251 for x in receiver), initial=0))
    credit_count = list(accumulate((x >= 251 for x in w), initial=0))
    expected = [
        [issue_count[t], credit_count[u]] for u, t in zip(issues, takes, strict=True)
    ]
    assert reports == expected
    sent = []
    got = []
    for j in range(301, 421):
        if signs[j - 7 : j] in ("++12+++", "+20+++1"):
            ord1 = next(k for k, x in enumerate(issues, 1) if x >= j)
            sent.append((j, ord1))
    for k, (date, c) in enumerate(reports):
        if 120 <= date < 168:
            b = reports[k - 1][1]
            a = reports[k - 2][1]
            if c - b == 5 or (b - a, c - b) == (4, 3):
                got.append((date, k + 1))
    return sent, got


def regular(q, rows, n):
    if q is None:
        return False
    if not q:
        return not rows
    return len(rows) == 4 * q and all(
        y[0] - x[0] == n // q for x, y in zip(rows, rows[1:])
    )


def check():
    summary = Counter()
    primary = Counter()
    tables = []
    for (flip, cold, panel), direction in zip(archive(), (False, True), strict=True):
        assert flip == direction
        s, h0, lane = X["initial"](1744, flip, cold)
        table = {}
        for ((prep, one, zero), (setup, trigger, pages, probe), reports), case in zip(
            panel, trials(), strict=True
        ):
            p = tuple(prep)
            assert case == (p, one, zero)
            h, turn = h0, lane
            for u, book in zip(p, setup, strict=True):
                h, turn, raw = X["replay"](h, s, [u], turn)
                assert raw == book
            q = price(h)
            end, turn = replay(h, s, turn, one, zero, trigger, pages)
            assert h == end and probe == X["replay"](h, s, [26], turn)[2]
            sent, got = measuring(pages, s, reports)
            match = [i for j, i in sent] == [i for j, i in got]
            src = regular(q, sent, 30)
            dst = regular(q, got, 12)
            table[case] = (q, sent, got, trigger)
            if p in P:
                i = P.index(p)
                assert q == (0, 1, 1, 2, 2, 1, 1)[i]
                a, b = TARGET[i]
                first = [z for z, _ in sent] == [
                    30 * j + x for j in range(10, 14) for x in a
                ]
                second = [z for z, _ in got] == [
                    12 * j + x for j in range(10, 14) for x in b
                ]
                if i < 5:
                    for j in range(10, 14):
                        delta = [c - 15 * j for _, c in reports[5 * j : 5 * j + 5]]
                        assert delta == [4 + (37 in p), 6, 10, 12 + (34 in p), 15], (
                            case,
                            j,
                            delta,
                        )
                primary[first, second, match, src, dst] += 1
                if not (first and second and match):
                    print("Primary miss", case, sent, got)
                continue
            summary[q, src, dst, match] += 1
        tables.append(table)
    print("Primary", dict(primary))
    print("Other sources", dict(summary))
    print(
        "Same readings across priorities",
        sum(v == tables[1][k] for k, v in tables[0].items()),
    )
    assert primary == {(True, True, True, True, True): 42}
    assert tables[0] == tables[1] and len(tables[0]) == 129
    totals = Counter()
    for (q, src, dst, match), n in summary.items():
        totals[q, "tested"] += n
        if src:
            totals[q, "11"] += n
        if dst:
            totals[q, "18"] += n
        if match:
            totals[q, "same"] += n
        if src and dst and match:
            totals[q, "joint"] += n
    assert [totals[q, "tested"] for q in (0, 1, 2, None)] == [50, 70, 20, 76]
    assert [totals[q, "joint"] for q in (0, 1, 2)] == [18, 34, 0]
    q, src, dst, _ = tables[0][(20, 37), 240, 240]
    assert (
        q == 2
        and src == tables[0][(34, 37), 240, 240][1]
        and [z for z, _ in dst] == [12 * j + x for j in range(10, 14) for x in (1, 8)]
    )
    print("Control totals", dict(totals))
    return tables[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
