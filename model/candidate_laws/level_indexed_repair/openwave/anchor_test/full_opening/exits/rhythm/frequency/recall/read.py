"""Rebuild admissions, every signed book, payment matches, clock reports and job."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "third" / "read.py"))
F, X, D = T["F"], T["X"], T["F"]["D"]
PRIME = [0] * 2 + [1] * 68
STARTS = ("", "A", "B", "AB", "BA", "AA", "BB")
RAW = "1b55ab3c736d897372952ac58048e272caa712d8f1c0e5cdb62be43c8066d78d"


def release(hand, lane, slots, money, payer, gain, prefix=False):
    """Independent implementation. Local contact determines the bid."""
    hand = hand.copy()
    balances = [0] * 38
    for u in money:
        balances[u] += 1
    words = [bytearray() for _ in balances]
    gate = None
    reports = []
    mark = issues = visits = 0
    while any(balances):
        if lane == 1:
            visits += 1
        incoming = [set() for _ in balances]
        for u in range(lane, 38, 2):
            for _ in range(min(3, balances[u])):
                d = hand[u]
                hand[u] = (d + 1) % 3
                words[u].append(248 + d)
                balances[u] -= 1
                issues += u == 18
                if (v := D[u][d]) < 38:
                    assert u not in incoming[v]
                    incoming[v].add(u)
        for v in range(1 - lane, 38, 2):
            balances[v] += len(incoming[v])
            words[v].extend(251 + j for j, u in enumerate(slots[v]) if u in incoming[v])
        mark += len(incoming[11])
        if 11 in incoming[18]:
            reports.append([issues, mark])
        if gain and gate is None and payer in incoming[30]:
            gate = len(words[30])
            balances[30] += gain
        lane = 1 - lane
        if prefix and len(words[18]) >= 11:
            break
    pages = {str(u): w.hex() for u, w in enumerate(words) if w}
    return hand, lane, pages, gate, reports, visits


def order(preparation):
    return [
        b"".join(bytes.fromhex(page.get(str(v), "")) for page in preparation)
        for v in range(38)
    ]


def totals(book):
    return [Counter(bytes.fromhex(book.get(str(v), ""))) for v in range(38)]


def threshold(hand, lane, slots):
    # Check every smaller amount and saturate the opening through posting 11.
    for n in range(49):
        ix = []
        for payer in (29, 37):
            _, _, b, _, _, visits = release(hand, lane, slots, [1] * n, payer, 2, True)
            row = bytes.fromhex(b.get("18", ""))
            ix.append(len(row) >= 10 and row[9] >= 251)
            if n == 48:
                assert (
                    len(row) >= 11
                    and visits == (12 if payer == 29 else 11)
                    and 3 * visits <= n
                )
        assert ix == [False, n >= 15], (n, ix)
    return 12


def check_readout(r, slots, flip):
    mode, gain, n = r["selector"], r["gain"], r["budget"]
    words = order(r["preparation"])
    assert [x >= 251 for x in words[30]] == [True, False, True, False]
    a, b = [slots[30][x - 251] for x in words[30] if x >= 251]
    assert (a, b) == ((29, 37) if r["prep"] == "AB" else (37, 29))
    payer = {"first": a, "second": b, "fixed": 29}[mode]
    assert r["payer"] == payer
    book = T["C"]["Books"](slots, r["release"])
    assert book.got[30][payer][0] <= (r["gate"] or len(book.rows[30]))
    early = n > 10 and gain == 2 and payer == 37
    ten, eleven = book.rows[18][9:11]
    assert (ten >= 251, eleven >= 251) == (early, not early)
    if n > 10 and gain == 2:
        assert r["gate"] == (5 if early else 7)
        path = []
        point = r["gate"]
        for u, v, j in ((30, 37, 2), (37, 26, 2), (26, 17, 2), (17, 18, 3)):
            assert point < book.sent[u][v][j - 1]
            point = book.got[v][u][j - 1]
            path.append((book.sent[u][v][j - 1], point))
        if not flip:
            assert path == (
                [(7, 5), (8, 9), (10, 13), (14, 10)]
                if early
                else [(8, 5), (8, 10), (11, 14), (15, 11)]
            )
        elif early:
            assert 10 in book.got[18][11]
        assert point == (10 - int(flip) if early else 11)
        assert r["reports"][:3] == [[1, 1], [4, 5], [7, 7 if early else 8]]
    return early


def check_rates(r, slots, saved):
    j = STARTS.index(r["prep"])
    assert saved == (0, 1, 1, 2, 2, 1, 1)[j]
    rate = (0, 1, 1, 2, 1, 2, 1)[j]
    m = ((), (28,), (30,), (13, 28), (28,), (13, 28), (24,))[j]
    t = ((), (2,), (3,), (0, 2), (2,), (0, 2), (2,))[j]
    d = ((), (8,), (9,), (1, 7), (8,), (1, 7), (6,))[j]
    pages = r["release"]
    sent, got = F["measuring"](pages, slots, r["reports"])
    assert [i for _, i in sent] == [i for _, i in got]
    assert F["regular"](rate, sent, 30) and F["regular"](rate, got, 12)
    assert [a for a, _ in sent] == [30 * k + v for k in range(10, 14) for v in m]
    assert [a for a, _ in got] == [12 * k + v for k in range(10, 14) for v in d]
    book = T["C"]["Books"](slots, pages)
    ticks = [book.bounds(book.bracket(11, a), 14, book.sent[14][13]) for a, _ in sent]
    assert ticks == [(4 * k + v, 4 * k + v) for k in range(10, 14) for v in t], (
        r["prep"],
        ticks,
    )


def inventory():
    out = set()
    for p in ("AB", "BA"):
        for n in (10, 48, 91, 160):
            out.update((p, n, k, 2) for k in ("first", "second", "fixed"))
            if n > 10:
                out.update(
                    ((p, n, "first", 0), (p, n, "first", 1), (p, n, "second", 1))
                )
    return out | {(p, n, "both", 0) for p, n in product(STARTS, (240, 300))}


def panel(data, flip):
    assert data["flip"] == flip
    slots, h0, l0 = X["initial"](1744, flip, data["cold"])
    initial, lane, prime = X["replay"](h0, slots, PRIME, l0)
    runs = {}
    arrangements = {}
    paid = 0
    for r in data["runs"]:
        p, n, mode, gain = key = tuple(
            r[k] for k in ("prep", "budget", "selector", "gain")
        )
        assert key not in runs
        runs[key] = r
        assert prime == r["prime"] and len(p) == len(r["preparation"])
        h, side = initial, lane
        ops = [34 if letter == "A" else 37 for letter in p]
        for u, page in zip(ops, r["preparation"], strict=True):
            h, side, expected = X["replay"](h, slots, [u], side)
            assert page == expected
        arrangements[p] = (h, side, order(r["preparation"]))
        both = mode == "both"
        money = [0] * (n - 2) + [1] * (n - 68) if both else [1] * n
        end, turn, pages, gate, reports, _ = release(
            h, side, slots, money, r["payer"], gain
        )
        assert (pages, gate, reports) == (r["release"], r["gate"], r["reports"])
        if both:
            assert not r["restore"] and r["payer"] is None
        else:
            paid += check_readout(r, slots, flip)
            rest = (
                [0] * 238
                + [1] * (172 - n)
                + [26] * 2
                + [30] * (2 - gain)
                + list(range(32, 37)) * 6
            )
            end, turn, expected = X["replay"](end, slots, rest, turn)
            assert expected == r["restore"]
        assert end == X["RUN"](D, slots, h0, ops)[0]
        assert r["probe"] == X["replay"](end, slots, [26], turn)[2]
        if both:
            check_rates(r, slots, F["price"](end))
        else:
            assert [
                sum(x >= 251 for x in bytes.fromhex(r["probe"][k]))
                for k in ("13", "16")
            ] == [3, 3]
    assert runs.keys() == inventory()
    ab, a, left = arrangements["AB"]
    ba, b, right = arrangements["BA"]
    assert ab == ba and (a, b) == (0, 1)
    assert [i for i in range(38) if left[i] != right[i]] == [30, 37]
    assert list(map(Counter, left)) == list(map(Counter, right))
    for side in (a, b):
        visits = threshold(ab, side, slots)
    for (p, n, mode, gain), r in runs.items():
        if p != "AB":
            continue
        other = runs["BA", n, mode, gain]
        assert totals(r["release"]) == totals(other["release"])
        assert r["probe"] == other["probe"]
        if mode == "both":
            assert (
                release(ab, b, slots, [0] * (n - 2) + [1] * (n - 68), None, 0)[2]
                == other["release"]
            )
            continue
        assert r["restore"] == other["restore"]
        first = runs[p, n, "first", gain]
        assert totals(r["release"]) == totals(first["release"])
        if mode == "fixed" or not gain:
            assert r["release"] == other["release"] and r["reports"] == other["reports"]
        else:
            swap = runs["BA", n, "second" if mode == "first" else "first", gain]
            assert r["release"] == swap["release"] and r["reports"] == swap["reports"]
            if gain == 1 or n == 10:
                assert [
                    u for u in r["release"] if r["release"][u] != other["release"][u]
                ] == ["30"]
                assert r["reports"] == other["reports"]
    assert paid == 6
    print(
        len(runs),
        "releases, priority reversed",
        flip,
        "early",
        paid,
        "budget threshold 15, at most this many visits",
        visits,
    )


def main():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RAW
    for data, flip in zip(json.loads(raw), (False, True), strict=True):
        panel(data, flip)


if __name__ == "__main__":
    main()
