"""Test timing assumptions on the twelve-buyer A/B/C books using exact arithmetic."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
G = run_path(str(LAW / "openRSI/switch/gaps.py"))
M = G["M"]
PRICES = json.loads((HERE / "prices.json").read_text())
U, Y, Z, X = 5, 12, 25, 27
CLOCKS = (U, Z, X)
EXCEPTION = "204132504"


def symbol(word, i, length):
    return word[max(0, i + 1 - length) : i + 1]


def price_key(v, word, i, fixed):
    if fixed and v == Z and symbol(word, i, 9) == EXCEPTION:
        return (v, EXCEPTION)
    return (v, symbol(word, i, 4))


def price(key):
    v, w = key
    if w == EXCEPTION:
        assert v == Z
        return PRICES["exception"]
    return PRICES["prices"][str(v)].get(w, PRICES["default"])


class Trial:
    def __init__(self, tag, row):
        self.tag = tag
        assert row["start"]["18"][0] == 57
        G["read"](row, "collar")
        roster = {int(k): v for k, v in row["roster"].items()}
        words = {int(k): bytes.fromhex(v) for k, v in row["collar"]["words"].items()}
        self.text = {k: "".join(map(str, w)) for k, w in words.items()}
        assert all(set(text) <= set("012345") for text in self.text.values())
        self.credit = {}
        self.journal = {}
        self.index = {}
        self.prev = defaultdict(list)
        for v, word in words.items():
            credit = row["start"][str(v)][0]
            self.journal[v] = []
            counts = Counter()
            for i, (inc, other) in enumerate(M["answer"](v, word, roster)):
                credit += inc
                self.credit[v, i] = credit
                a, b = (other, v) if inc else (v, other)
                counts[a, b] += 1
                event = (a, b, counts[a, b])
                assert (v, event) not in self.index
                self.index[v, event] = i
                self.journal[v].append(event)
                self.prev[event]
                if i:
                    self.prev[event].append((v, self.journal[v][i - 1]))
        for e in self.prev:
            a, b, _ = e
            assert (a, e) in self.index and ((b, e) in self.index or b == row["sink"])
        assert len(self.journal) == 241 and len(self.journal[Y]) == 215
        assert sum(e[1] == row["sink"] for e in self.prev) == 5
        self.order = list(
            TopologicalSorter(
                {e: [p for _, p in prev] for e, prev in self.prev.items()}
            ).static_order()
        )

    def contact(self, i):
        """Y entry i gives (external site, external entry, incoming at Y, ordinal)."""
        e = self.journal[Y][i]
        a, b, n = e
        v = a if b == Y else b
        assert v in CLOCKS
        return v, self.index[v, e], int(b == Y), n

    def block(self, v, start, stop, length):
        return Counter(
            symbol(self.text[v], j, length) for j in range(start + 1, stop + 1)
        )

    def form(self, i):
        v, j, incoming, _ = self.contact(i)
        terms = Counter(price_key(v, self.text[v], k, True) for k in range(j + 1))
        terms["origin", v, self.tag] += 1
        terms["round", v, self.tag] += incoming
        return terms

    def witness(self, mode):
        # Integer numerators in sixths, with an extra factor for strict order.
        scale = 20
        table = PRICES[mode][self.tag]
        delay = {}
        for e in self.order:
            a, b, _ = e
            if Y in (a, b):
                v = b if a == Y else a
                r = table[str(v)][1]
                assert r == (72 if mode == "vary" and self.tag != "B" and v == X else 6)
                delay[e] = scale * r // 2
            else:
                delay[e] = 1
        anchors = {}
        for v in CLOCKS:
            origin, r = table[str(v)]
            time = scale * (origin + r // 2)
            for i, e in enumerate(self.journal[v]):
                tick = price(price_key(v, self.text[v], i, mode == "fixed"))
                assert tick >= 6
                time += scale * tick
                anchors[v, e] = time
        # A payment has an issue date s and a receipt date s + delay.
        # Enforce successive local dates at every station, including Y.
        issued = {}
        for e in self.order:
            earliest = max(
                (
                    issued[p] + (p[1] == v) * delay[p] - (e[1] == v) * delay[e] + 1
                    for v, p in self.prev[e]
                ),
                default=-(10**12),
            )
            dates = [
                anchors[v, e] - (e[1] == v) * delay[e]
                for v in e[:2]
                if (v, e) in anchors
            ]
            issued[e] = dates[0] if dates else earliest
            assert issued[e] >= earliest, (self.tag, mode, e, earliest - issued[e])
        times = {}
        for v, book in self.journal.items():
            dates = [issued[e] + (e[1] == v) * delay[e] for e in book]
            assert all(a < b for a, b in pairwise(dates))
            for e, d in zip(book, dates):
                if (v, e) in anchors:
                    assert anchors[v, e] == d
            times[v] = dates
        assert min(b - a for a, b in pairwise(times[Y])) >= 6 * scale
        return times


def read():
    raw = decompress((G["SOURCE"] / "source.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == G["DIGEST"]
    rows = json.loads(raw)
    return [Trial(tag, rows[M[tag]]) for tag in "ABC"]


def matches(t, indices, expected):
    assert [t.contact(i) for i in indices] == expected


def difference(first, second):
    d = first.copy()
    d.subtract(second)
    return {k: v for k, v in d.items() if v}


def control(b):
    # ISSUES.md uses only outbound flights. Also require fixed reverse flight at Z.
    matches(
        b,
        (142, 144, 213, 214),
        [(X, 141, 0, 25), (Z, 108, 1, 19), (Z, 172, 1, 30), (X, 211, 0, 37)],
    )
    x = sum(1 + (e[1] == X) for e in b.journal[X][142:212])
    z = sum(1 + 4 * (e[0] == Y and e[1] == Z) for e in b.journal[Z][109:173])
    assert (x, z) == (105, 112) and x < z
    print("ISSUES prices on B give X", x, "< Z", z, "despite enclosure.")


def within(a):
    matches(
        a,
        (178, 179, 182, 185, 190, 191),
        [
            (U, 177, 0, 31),
            (Z, 142, 1, 25),
            (Z, 148, 1, 26),
            (U, 183, 0, 32),
            (U, 189, 0, 33),
            (Z, 154, 1, 27),
        ],
    )
    for v, j in ((U, 177), (Z, 142)):
        assert a.block(v, j, j + 6, 3) == a.block(v, j + 6, j + 12, 3)
    assert a.block(Z, 142, 148, 4) == a.block(Z, 148, 154, 4)
    assert difference(a.block(U, 177, 183, 4), a.block(U, 183, 189, 4)) == {
        "5041": 1,
        "3041": -1,
    }
    print("A requires at least four symbols. At four, U prices 5041 above 3041.")


def transfer(a, b):
    matches(
        a,
        (177, 179, 182, 183),
        [(X, 175, 0, 31), (Z, 142, 1, 25), (Z, 148, 1, 26), (X, 180, 1, 32)],
    )
    matches(
        b,
        (177, 178, 181, 183),
        [(Z, 137, 0, 31), (X, 175, 0, 31), (X, 180, 1, 32), (Z, 143, 0, 32)],
    )
    assert a.block(X, 175, 180, 9) == b.block(X, 175, 180, 9)
    assert a.block(Z, 142, 148, 8) == b.block(Z, 137, 143, 8)
    assert difference(b.block(Z, 137, 143, 9), a.block(Z, 142, 148, 9)) == {
        "504132504": 1,
        EXCEPTION: -1,
    }
    for n, (i, j) in enumerate(ECHOES):
        k = 142 + 6 * n
        matches(a, (i, j), [(Z, k, 1, 25 + n), (Z, k + 1, 0, 32 + n)])
        assert a.credit[Z, k + 1] == 170 + 3 * n
        assert (a.credit[Y, i], a.credit[Y, j]) == (
            (239, 239),
            (241, 242),
            (245, 245),
            (248, 248),
        )[n]
        assert symbol(a.text[Z], k + 1, 9) == ("504132504" if n else EXCEPTION)
    print("Transferring the X round trip requires nine symbols. At nine,")
    print("Y waits for the last three A returns must tie above the first.")


ECHOES = [(179, 180), (182, 186), (191, 192), (197, 198)]
GAPS = {"A": [171, 178, 182], "B": [163, 169, 177, 181, 182]}


def identity(a, b):
    # Exact signed coefficients for four slots plus a single exceptional price.
    h = Counter()
    for trial in (a, b):
        for i in GAPS[trial.tag]:
            h.update(trial.form(i + 1))
            h.subtract(trial.form(i))
    h[U, "1245"] += 1
    h[U, "2450"] += 1
    h["round", U, "B"] += 1
    assert difference(h, Counter()) == {
        ("round", X, "A"): 1,
        ("round", X, "B"): -1,
        (Z, "2504"): 1,
        (Z, EXCEPTION): -1,
    }
    assert [price((U, s)) for s in ("1245", "2450")] == [6, 6]


def substitute(a, b, out, drop):
    """Use one A wait in place of B's unique 231 wait in IMMEDIATE.md."""
    matches(a, (159, 160), [(X, 156, 1, 28), (X, 157, 0, 28)])
    matches(
        b,
        (150, 154, 155, 158, 159, 160),
        [
            (X, 150, 1, 27),
            (Z, 118, 1, 21),
            (X, 151, 0, 27),
            (X, 156, 1, 28),
            (Z, 120, 0, 28),
            (X, 157, 0, 28),
        ],
    )
    assert [b.credit[Y, i] for i in (150, 154, 158)] == [226, 228, 230]
    ax, ay = out["A"][X], out["A"][Y]
    bx, by, bz = out["B"][X], out["B"][Y], out["B"][Z]
    anchor = ax[157] - ax[156] - (ay[160] - ay[159]) - 20 * drop
    h = bx[151] - bx[150] - (by[155] - by[154]) - anchor
    c = bx[157] - bx[156] - (by[159] - by[158]) - anchor
    assert c == by[160] - by[159]
    for i, j in [
        (150, 154),
        (186, 189),
        (193, 195),
        (199, 201),
        (205, 207),
        (211, 213),
    ]:
        v, s, p, _ = b.contact(i)
        u, t, q, _ = b.contact(j)
        assert (v, u, p, q) == (X, Z, 1, 1)
        assert by[j] - by[i] == h + (bz[t] - bz[118]) - (bx[s] - bx[150])
    assert (h, c) == (290 * 20, 6 * 20)
    # Same X suffix, different number of Y entries before paying X.
    for arm, events, credits in [
        (a, [(159, 160), (164, 165), (170, 171), (176, 177)], [230, 232, 235, 238]),
        (b, [(164, 166), (169, 172), (175, 178)], [233, 236, 239]),
    ]:
        times = out[arm.tag][Y]
        for (i, j), number in zip(events, credits, strict=True):
            v, k, p, n = arm.contact(i)
            assert (v, p) == (X, 1) and arm.contact(j) == (X, k + 1, 0, n)
            assert arm.credit[Y, i] == number
            assert symbol(arm.text[X], k + 1, 9) == "123045123"
            assert arm.contact(i + 1)[2] == 0
            assert times[j] - times[i] == (ay[160] - ay[159]) + (
                20 * drop if arm is b else 0
            )
    assert ay[160] - ay[159] == (15 if drop == 0 else 4) * 120
    assert by[176] - by[175] == 9 * 120


def check():
    a, b, c = read()
    assert [len(t.order) for t in (a, b, c)] == [4856, 4822, 4856]
    assert [t.text[Z].count(EXCEPTION) for t in (a, b, c)] == [1, 0, 1]
    control(b)
    within(a)
    transfer(a, b)
    identity(a, b)
    for mode in ("fixed", "vary"):
        out = {t.tag: t.witness(mode) for t in (a, b, c)}
        if mode == "fixed":
            baseline = out
        else:
            assert baseline["B"] == out["B"]
            for tag in "ABC":
                assert [v - u for u, v in pairwise(baseline[tag][X])] == [
                    v - u for u, v in pairwise(out[tag][X])
                ]
        for tag, indices in GAPS.items():
            d = out[tag][Y]
            assert all(d[i + 1] - d[i] == 120 for i in indices)
        waits = [out["A"][Y][j] - out["A"][Y][i] for i, j in ECHOES]
        assert waits == [
            120 * w for w in ([4, 15, 15, 15] if mode == "fixed" else [15] * 4)
        ]
        d = price((Z, "2504")) - price((Z, EXCEPTION)) if mode == "fixed" else 0
        r = PRICES[mode]
        drop = r["A"][str(X)][1] - r["B"][str(X)][1]
        assert d + drop == 11 * 6
        substitute(a, b, out, drop)
        print(
            mode,
            "14,534 issues, 14,519 receipts. Y waits",
            [w // 120 for w in waits],
            "D",
            d // 6,
            "X round-trip decrease",
            drop // 6,
        )


if __name__ == "__main__":
    check()
