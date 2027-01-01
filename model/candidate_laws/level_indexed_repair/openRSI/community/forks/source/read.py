"""Price the same entrances on four local books and on closed work purchases."""

from array import array
from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
D, X = OLD["CONTACTS"], OLD["X"]
CORE = OLD["WORKERS"] + [1]
FEED = [45, 46, 43, 58]
ALL = CORE + FEED
N, START = 284397, 4096
DIGEST = "4a21bd98a2f659714b7b0f94d0d305c06feb81c9f071b1933d338dfa57a8490c"
NEIGHBOURS = {38: (37, 35, 33), 33: (0, 96, 38)}


def captures():
    raw = decompress((HERE.parent / "doors.gz").read_bytes())
    assert sha256(raw).hexdigest() == OLD["DIGEST"]
    rows = [r for r in json.loads(raw) if r["extended"]]
    data = decompress((HERE / "work.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    banks = json.loads(data)
    del data
    assert [r["reverse"] for r in rows] == [False, True]
    for row, (feed, purchases) in zip(rows, banks, strict=True):
        assert row["sites"] == ALL
        words = {
            u: bytes.fromhex(w) for u, w in zip(ALL, row["words"] + feed, strict=True)
        }
        assert [sha256(words[u]).hexdigest() for u in FEED] == row["feeder"]
        peers = dict(zip(ALL, row["incoming"], strict=True))
        first = dict(zip(ALL, row["first"], strict=True))
        yield words, peers, first, purchases


def funding(words, peers):
    """Follow the previous credit back by matched ordinals. No launch time input."""
    x = words[45]
    marks = [i for i, k in enumerate(x) if k == 2][START - 1 : START + N]
    assert len(marks) == N + 1
    returned = bytes(x.count(3 + peers[45].index(56), i, j) for i, j in pairwise(marks))
    assert Counter(returned) == {0: 172814, 1: 111583}
    for (u, v), (a, b) in zip(pairwise(FEED), ((3, 2), (8, 5), (21, 13)), strict=True):
        w = words[u]
        symbol = 3 + peers[u].index(v)
        code = D[v].index(u)
        paid = array("I", (i for i, k in enumerate(words[v]) if k == code))
        assert len(paid) == w.count(symbol)
        pos = w.count(symbol, 0, marks[0]) - 1
        assert pos >= 0
        earlier = [paid[pos]]
        for (i, j), bit in zip(pairwise(marks), returned, strict=True):
            delta = w.count(symbol, i, j)
            assert delta == (b if bit else a)
            pos += delta
            earlier.append(paid[pos])
        del paid
        marks = earlier
    # Check every gap between successive issues to 43 within the blocks.
    w = words[58]
    section = w[marks[0] : marks[-1]]
    plain, credited = bytes([2, 0, 1]), bytes([2, 0, 1, 3])
    assert section.count(plain) * 3 + section.count(credited) == len(section)
    assert section.count(credited) == section.count(3)
    net = bytearray()
    for (i, j), bit in zip(pairwise(marks), returned, strict=True):
        back = w.count(3, i, j)
        sent = j - i - back
        assert (sent, back) == ((39, 5) if bit else (63, 8))
        assert w.count(2, i, j) * 3 == sent
        assert w.count(credited, i, j) == back
        assert (sent // 3 - back) * 3 + back * 2 == sent - back
        net.append(sent - back)
    assert sum(net) == 13298592
    return returned, net


def bought(words, peers, first, purchases):
    """Use the new signed suffixes. Check issues, matched payments and restoration."""
    hands = {}
    for u, w in words.items():
        hands[u] = (first[u] + sum(w.count(i) for i in range(3))) % 3
    assert [(a, b) for a, b, _ in purchases] == [
        (1072, 1534),
        (3272, 547),
        (1071, 1534),
        (1072, 1533),
    ]
    result = []
    for a, b, raw in purchases:
        t, residue = {}, {}
        sends, gets = Counter(), Counter()
        for u, line in zip(ALL, raw, strict=True):
            w = bytes.fromhex(line)
            balance = {38: a, 33: b}.get(u, 0)
            issues = 0
            for k in w:
                if k < 3:
                    assert balance > 0 and k == (hands[u] + issues) % 3
                    balance -= 1
                    issues += 1
                    sends[u, D[u][k]] += 1
                else:
                    v = peers[u][k - 3]
                    assert v in words
                    balance += 1
                    gets[v, u] += 1
            assert balance == 0
            t[u], r = divmod(issues, 3)
            if r:
                residue[u] = r
        assert {p: q for p, q in sends.items() if p[1] != X} == gets
        assert sum(q for p, q in sends.items() if p[1] == X) == a + b
        result.append((t, residue, gets))
    assert result[2][1] == {38: 2, 37: 2} and result[3][1] == {33: 2, 0: 2}
    for j, (t, res, g) in enumerate(result[:2], 1):
        assert not res
        assert [t[u] for u in ALL] == [
            987 * j,
            329 * j,
            432 * j,
            1128,
            165 * j,
            144 * j,
            423,
            141,
            440,
            192,
            72,
            64,
            24,
            63 * j,
            24 * j,
            9 * j,
            3 * j,
        ]
        assert all(g[u, v] == t[u] for u in ALL for v in D[u] if v != X)
    t, _, g = result[0]
    return {
        u: F(g[u, c], t[c])
        for c, v in NEIGHBOURS.items()
        for u in v
        if u not in NEIGHBOURS
    }


def menu(bits, c):
    peers = NEIGHBOURS[c]
    k = bits[c]
    facing = tuple(bits[v] for v in peers)
    mask = tuple(D[v][d] == c for v, d in zip(peers, facing, strict=True))
    p = D[c][k]
    assert not mask[peers.index(p)]
    x, y, z = [int(u == p or b) for u, b in zip(peers, mask, strict=True)]
    return facing, k, (x, y, z, x * y, x * z, y * z, x * y * z)


def catalogue(words, peers, returned, net, on_cut=None):
    """Read the reports just before the next entrance. Keep the physical return mark."""
    at = dict.fromkeys(CORE, 0)
    last = dict.fromkeys(CORE)
    readings = {}
    for i in range(START + N):
        if i == START:
            start = last.copy()
        if i >= START:
            j = i - START
            assert (last[56] == 0) == returned[j]
            assert all(D[v][last[v]] != u for u in CORE if (v := D[u][last[u]]) in last)
            key = bytes(last.values())
            readings[key] = net[j]
            if on_cut is not None:
                on_cut(i, at, last)
        previous, u = 45, 56
        while u in last:
            k = at[u]
            incoming, door = words[u][k : k + 2]
            assert incoming == 3 + peers[u].index(previous) and 0 <= door < 3
            if last[u] is not None:
                assert door == (last[u] + 1) % 3
            last[u] = door
            at[u] += 2
            previous, u = u, D[u][door]
    assert len(readings) == N
    assert last == start
    return readings


def arm(*branches):
    return F(1) / (3 - sum(branches))


def volumes(r):
    """Seven principal minors of the work responses in the three contact directions."""
    total = 3 - sum(r)
    g = [
        [int(i == j) * x + (1 - x) * (1 - y) / total for i, x in enumerate(r)]
        for j, y in enumerate(r)
    ]
    assert all(sum(row) == 1 for row in g)
    a, b, c = [g[i][i] for i in range(3)]
    x, y, z = g[0][1], g[0][2], g[1][2]
    return (
        a,
        b,
        c,
        a * b - x * x,
        a * c - y * y,
        b * c - z * z,
        a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x,
    )


def targets(r):
    return {
        38: volumes([r[37], r[35], arm(r[0], r[96])]),
        33: volumes([r[0], r[96], arm(r[37], r[35])]),
    }


def summarize(readings):
    """Project to twelve, retaining the number of actual source units spent."""
    reports = Counter()
    for key, m in readings.items():
        reports[key[:-1]] += m
    assert len(reports) == 108990 and sum(reports.values()) == 13298592
    blocks = [[0] * 15 for _ in range(4)]
    for h, m in reports.items():
        saved = dict(zip(CORE[:-1], h, strict=True))
        i = 2 * (saved[56] == 0) + (saved[64] == 0)
        assert m == (165, 110, 102, 68)[i]
        row = blocks[i]
        row[0] += 1
        for u, idx in ((38, 1), (33, 8)):
            _, _, bits = menu(saved, u)
            for j, x in enumerate(bits):
                row[idx + j] += x
    return reports, list(zip(*blocks, strict=True))


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def check_survey(rows, r):
    """Recover the older two samples, then three feeder cuts and the whole tree."""
    leaf = arm()
    assert r == {37: leaf, 35: F(144, 329), 0: F(3, 8), 96: F(55, 141)}

    def projected(w, ports):
        total = dot(rows[0], w)
        predicted = targets(ports)
        for j, u in enumerate((38, 33)):
            data = [dot(row, w) for row in rows[1 + 7 * j : 8 + 7 * j]]
            assert data == [total * p for p in predicted[u]]
        return total

    restored = projected(
        (1, 1, 1, 1), {**r, 35: arm(leaf, leaf), 96: arm(arm(leaf, leaf))}
    )
    assert restored == 108990
    for n, b in [(1, 1), (3, 2), (8, 5), (21, 13), (55, 34)]:
        ports = {**r, 35: arm(leaf, arm(1 - F(b, n)))}
        assert (ports == r) == (n == 55)
        assert projected((3 * n, 2 * n, 3 * b, 2 * b), ports) == 172814 * n + 111583 * b
    target = (165, 110, 102, 68)
    assert [dot(row, target) for row in rows] == [
        13298592,
        7750500,
        8180937,
        8229465,
        4179075,
        4227603,
        4658040,
        2202408,
        7895097,
        7956960,
        8229465,
        4118235,
        4390740,
        4452603,
        2178648,
    ]
    # A two-class reweighting can equalize the two volumes but misses the purchase.
    assert [
        dot(tuple(b - a for a, b in zip(rows[14], rows[7], strict=True)), w)
        for w in [(3, 2, 3, 2), (0, 0, -3, -2)]
    ] == [-72, 1320]


def det(rows):
    if not rows:
        return 1
    return sum(
        (-1) ** i * x * det([r[:i] + r[i + 1 :] for r in rows[1:]])
        for i, x in enumerate(rows[0])
    )


def calibrate(rows):
    readings = [rows[i] for i in (0, 2, 3, 6)]
    assert readings == [
        (40358, 25870, 26059, 16703),
        (25287, 16203, 15294, 9798),
        (25083, 16047, 15984, 10224),
        (14562, 9306, 8469, 5409),
    ]
    assert det(readings) == -429981696
    rival = (26108, -40684, -39037, 60833)
    assert [dot(row, rival) for row in readings] == [0, 0, 0, 20736]
    assert (
        min(1000 * a - abs(b) for a, b in zip((165, 110, 102, 68), rival, strict=True))
        > 0
    )


def balance(reports):
    """All alternatives keeping the two gates fixed, including ones never selected."""
    ids = CORE[:-1]
    # A comparison tree fixes a root with a collector and directs all edges away from it.
    order = [37]
    parent = {37: X}
    for u in order:
        for v in D[u]:
            if v in ids and v not in parent:
                order.append(v)
                parent[v] = u
    assert set(order) == set(ids)
    counts = Counter()
    for key, m in reports.items():
        for i, u in enumerate(ids):
            for k in range(key[i] + 1, 3):
                if u in (56, 64) and key[i] == 0:
                    continue
                v = D[u][k]
                if v in parent and D[v][key[ids.index(v)]] == u:
                    continue
                changed = key[:i] + bytes([k]) + key[i + 1 :]
                assert reports[changed] == m
                counts[u] += 1
    # A signed trade preserving every proper marginal. Remove one parent door
    # per worker, and one collector door at the root. All 2^12 cells are legal.
    cube = [b""]
    for u in ids:
        omitted = D[u].index(parent[u])
        cube = [key + bytes([i]) for key in cube for i in range(3) if i != omitted]
    assert len(set(cube)) == 4096 and all(reports[k] > 1 for k in cube)
    for i in range(12):
        assert set(Counter(k[:i] + k[i + 1 :] for k in cube).values()) == {2}
    assert sum(counts.values()) == 827397
    print("Balance comparisons", sum(counts.values()))


def remote(w, peers, suffix):
    """At 38 only, use the past-gap table and one paid suffix."""
    _, predict, _, _ = run_path(str(HERE.parent / "pulses.py"))["calibration"]()
    sources = [peers[k - 3] for k in w[::2]]
    at = [i for i, v in enumerate(sources) if v == 33]
    gaps = [(b - a) // 3 for a, b in pairwise(at)]
    assert all((b - a) % 3 == 0 for a, b in pairwise(at))
    start, stop = 300, 300 + 10152
    count = Counter(sources[at[start] : at[stop]])
    events = sum(predict[tuple(gaps[i - 49 : i])] for i in range(start, stop))
    assert count == {35: 50352, 33: 10152, 37: 7563} and events == 216
    print("38 counts by sender", count, "Predicted pulses", events)
    turns = count.total() // 3
    right = F(count[33], turns)
    r96 = (7 + F(events, count[33])) / 18
    paid = bytes.fromhex(suffix)
    assert paid.count(0) == paid.count(1) == paid.count(2)
    return {
        37: F(count[37], turns),
        35: F(paid.count(3 + peers.index(35)), paid.count(0)),
        0: 3 - 1 / right - r96,
        96: r96,
    }


def check():
    first = None
    for words, peers, doors, purchases in captures():
        r = remote(words[38], peers[38], purchases[0][2][0])
        assert r == bought(words, peers, doors, purchases)
        ret, net = funding(words, peers)
        atlas = catalogue(words, peers, ret, net)
        reports, rows = summarize(atlas)
        check_survey(rows, r)
        calibrate(rows)
        if first is None:
            balance(reports)
            first = reports
        else:
            assert first == reports
        print("All fourteen forecasts match. Feed and gate returns", r[35], r[96])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
