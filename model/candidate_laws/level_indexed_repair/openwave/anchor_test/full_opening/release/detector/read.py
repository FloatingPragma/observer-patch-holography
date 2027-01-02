"""The same free payers, one local change, and a comparison two links away."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "early" / "payers.py"))
E = P["E"]
R, B = E["R"], E["B"]
PROGRAMS = ((25, 9, 15), (25, 9, 35, 15), (25, 15, 2), (25, 15, 35, 2), (25, 10))
W = 35
HASH = "9c1060f992ad8bd56b10c3f751dc66756aabcfcca75b1af8720be5cff1a4fba0"
SECOND = ("110000", "111111", "111111", "000000")
PRICE = (21, 47, 94, 96, 20)
SEEN = ("000010", "100110", "011110", "000110")


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == HASH
    dictionary, rows = json.loads(raw)
    data = {}
    for f, program, n, t, opening, p, segments in rows:
        i = PROGRAMS.index(tuple(program))
        key = (f, n, i, t)
        assert key not in data
        data[key] = opening, p, [[dictionary[j] for j in row] for row in segments]
    keys = set(product(range(2), (96, 102), range(4), (0, *range(25, 43))))
    for f, n, i in product(range(2), (108, 120), (0, 4)):
        for t in (0, n - 56 + int(i == 4)):
            keys.add((f, n, i, t))
    assert set(data) == keys and len(keys) == 320
    return data


def price(pg):
    return sum(op < 251 for s in pg for op in bytes.fromhex(s))


def bits(row):
    _, p, segments = row
    return "".join(map(str, E["bits"](bytes.fromhex(segments[-1][35])[p:])))


def compare(data, doors, orders, hand):
    starts = {}
    for f, i in product(range(2), range(5)):
        h, runs, _ = B["run"](doors, orders[f], hand, PROGRAMS[i])
        starts[f, i] = h, runs[-1][0], [R["pages"]([r]) for r in runs]
    for f in range(2):
        for i in (0, 2):
            h, lane, books = starts[f, i]
            g, other, shifted = starts[f, i + 1]
            assert lane == other
            assert books == shifted[:2] + shifted[3:]
            assert [u for u, x in enumerate(shifted[2]) if x] == [W]
            assert bytes.fromhex(shifted[2][W]) == bytes([249])
            assert doors[W][h[W]] == 38 and h[W] == 1 and g[W] == 2
            assert [u for u in range(38) if h[u] != g[u]] == [W]
        assert starts[f, 0][0][W] == starts[f, 2][0][W]
        assert all(
            [s[W] for s in starts[f, i][2]] == [s[W] for s in starts[f, i + 2][2]]
            for i in (0, 1)
        )
    for (f, n, i, t), (opening, p, segments) in data.items():
        h, lane, setup = starts[f, i]
        assert setup == segments[:-1] and opening == [lane, h]
        end, pg, cut, _ = R["service"](
            h, lane, doors, orders[f], (n, n), t, 3 if t else 0
        )
        assert pg == segments[-1] and p == cut
        assert price(pg) == 70 * n + (PRICE[i] if t else 0)
        w = bytes.fromhex(pg[W])
        if t:
            assert p == 2 * t - 1
            free = bytes.fromhex(data[f, n, i, 0][2][-1][W])
            assert w[:p] == free[:p]
        else:
            assert end == h
            payers = (22, 28) if i != 4 else (28, 22)
            assert len(w) == 2 * n
            assert all(v < 251 for v in w[1::2])
            assert tuple(orders[f][W][op - 251] for op in w[::2]) == payers * (n // 2)
    print("Both traversals stored once. Programs", len(data))
    return starts


def profiles(data, doors, orders):
    codes = {}
    answers = {}
    for f, n, i in product(range(2), (96, 102), range(4)):
        records = [bits(data[f, n, i, t]) for t in range(25, 43)]
        assert "".join(row[1] for row in records) == SECOND[i] * 3
        assert records == records[:6] * 3 and R["period"](records[:6]) == 6
        key = f, n, i, 0
        reports = P["histories"](data[key][2][-1], doors, orders[f])
        assert (
            P["encode"](reports)[24:30] == ("001110", "100001", "000010", "000000")[i]
        )
        stream = "".join(str(int(s[-4:] in ("IIRR", "IRIR"))) for s in reports)
        assert stream[24:42] == SEEN[i] * 3
        for t, reply in zip(range(25, 43), records, strict=True):
            # The six receipts ending at t must have already arrived.
            token = stream[t - 6 : t]
            pair = (i, (t - 25) % 6)
            assert codes.setdefault(token, pair) == pair
            assert answers.setdefault(pair, reply) == reply
    assert len(codes) == len(answers) == 24
    assert (
        len({tuple(answers[i, (j + d) % 6] for d in range(6)) for i, j in answers})
        == 24
    )
    for i in range(4):
        print(PROGRAMS[i], SECOND[i], PRICE[i], *(answers[i, j] for j in range(6)))


def prefix(pg, doors, slots, t):
    # Take the latest matching issue from each sender. Stop that prefix at
    # the issue, never at a simultaneous or later point in another book.
    words = [bytes.fromhex(w) for w in pg]
    control = [j for j, u in enumerate(words[35], 1) if u >= 251][t - 1]
    out = {W: words[W][:control]}
    for src, dst in ((22, W), (28, W), (15, 28)):
        num = out[dst].count(251 + slots[dst].index(src))
        assert num > 0
        end = [
            j for j, u in enumerate(words[src], 1) if u == 248 + doors[src].index(dst)
        ][num - 1]
        out[src] = words[src][:end]
    return out


def add_original(data):
    # No new acquisition required for (25,10) on 96 and 102.
    for file, digest in (
        ("../whole/books.json.gz", E["OLD"]["DIGEST"]),
        ("books.json.gz", E["EARLY"]),
    ):
        for f, n, b, t, d, cut, before, pg in E["rows"](file, digest):
            if b == 10 and ((t == 0 and d == 0) or (t == 41 and d == 3)):
                key = f, n, 4, t
                assert key not in data
                data[key] = None, cut, [before, pg]


def extend(data, starts, doors, orders):
    add_original(data)
    for f in (False, True):
        links = orders[f]
        last = {}
        block = {}
        for i in (0, 4):
            h, lane, _ = starts[f, i]
            _, pg, _, (a, b, _) = R["service"](
                h, lane, doors, links, (96, 96), 0, 0, (82, 96, 110)
            )
            assert pg == data[f, 96, i, 0][2][-1]
            assert a[0] == b[0] and [
                u - v for u, v in zip(a[1], b[1], strict=True)
            ] == [6, 6] + 36 * [0]
            shift = int(i == 4)
            for t in (0, 40 + shift):
                goal = t - shift if t else 0
                row = data[f, 96, i, t]
                more = data[f, 102, i, 0] if not t else None
                assert price(row[2][-1]) == 70 * 96 + (PRICE[i] if t else 0)
                if goal:
                    assert row[1] == 2 * t - 1 and row[1] > b[2][W]
                    assert bits(row) == ("00011" if i else "00110")
                if more:
                    for x, y, w, z in zip(
                        a[2], b[2], row[2][-1], more[2][-1], strict=True
                    ):
                        assert w[: 2 * x] + w[2 * x : 2 * y] + w[2 * x :] == z
            q = prefix(pg, doors, links, 40 + shift)
            following = prefix(data[f, 102, i, 0][2][-1], doors, links, 46 + shift)
            for u in (W, 22, 28, 15):
                start, end = a[2][u], b[2][u]
                assert end < len(q[u])
                repeated = q[u][start:end]
                extra = following[u][len(q[u]) :]
                assert following[u] == q[u] + extra
                assert repeated + q[u][start:] == q[u][start:] + extra
                assert len(extra) == {35: 12, 22: 18, 28: 18, 15: 24}[u]
                block[i, u] = extra
            last[i] = q
        for u in (W, 22, 28):
            assert block[0, u] == block[4, u]
        for n in (96, 102, 108, 120):
            # The 102 pulse records use earlier dates in the archives.
            copies = []
            for i in (0, 4):
                shift = int(i == 4)
                t = n - 56 + shift
                pg = data[f, n, i, 0][2][-1]
                pre = prefix(pg, doors, links, t)
                for u in pre:
                    assert pre[u] == last[i][u] + block[i, u] * ((n - 96) // 6)
                assert pre[W][-1] == 251 + links[W].index(28)
                assert "".join("R" if op >= 251 else "I" for op in pre[15][-3:]) == (
                    "III" if i else "RII"
                )
                if n != 102:
                    row = data[f, n, i, t]
                    assert row[1] == len(pre[35])
                    for u, w in pre.items():
                        assert bytes.fromhex(row[2][-1][u]).startswith(w)
                    assert bits(row) == ("00011" if i else "00110")
                copies.append(pre)
            for u, r, s in ((35, 79, 12), (22, 98, 18), (28, 76, 18)):
                j = r + s * ((n - 96) // 6)
                p, q = (c[u] for c in copies)
                assert p[-j:] == q[-j:]
                assert p[-j - 1 :] != q[-j - 1 :]
        print("Reversed", f, "matching signed suffixes and 15 comparison passed")


def check():
    doors, order, hand, _ = B["opening"]()
    orders = order, [s[::-1] for s in order]
    data = archive()
    profiles(data, doors, orders)
    starts = compare(data, doors, orders, hand)
    extend(data, starts, doors, orders)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
