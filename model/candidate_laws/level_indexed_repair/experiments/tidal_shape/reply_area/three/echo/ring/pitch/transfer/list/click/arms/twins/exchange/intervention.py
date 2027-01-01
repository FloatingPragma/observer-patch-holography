"""Check the same clock choice on interventions, including a paired delay control."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import accumulate
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
BASE = next(d for d in HERE.parents if d.name == "level_indexed_repair")
G = run_path(
    str(BASE / "openRSI/switch/transit/intake/dial/radar/inquiry/gateway/check.py")
)
R, D = G["R"], G["D"]
Q = run_path(str(HERE / "spacing.py"))
P = run_path(str(HERE / "frame.py"))
S = run_path(str(HERE / "split.py"))


def paired(books, paid, clocks):
    """Build joint assignments. Interior receipt dates move by +d."""
    order, edges, _ = Q["topology"](books, paid)
    off = list(accumulate(map(len, books), initial=0))
    fixed = {}
    slope = [0] * off[-1]
    for u, dates in clocks.items():
        for i, stamp in enumerate(dates):
            if books[u][i] < 3:
                fixed[off[u] + i] = stamp
        for i, v, j in paid[u]:
            node = off[v] + j
            fixed[node] = dates[i]
            slope[node] = -1
    for lo, hi, gap in ((0, 500, 0), (100, 200, 1)):
        value = [-(10**6)] * off[-1]
        for i in order:
            if i in fixed:
                assert value[i] <= fixed[i]
                value[i] = fixed[i]
            for j, step in edges[i]:
                a = step + slope[i] - slope[j]
                value[j] = max(value[j], value[i] + max(lo * a, hi * a) + gap)
        for d in (lo, hi):
            # Reconstruct and check every local entry.
            dates = []
            for u, b in enumerate(books):
                row = [value[k] + slope[k] * d for k in range(off[u], off[u + 1])]
                dates.append(row)
            for u, row in enumerate(dates):
                for i, v, j in paid[u]:
                    row[i] = dates[v][j] + d
                    assert (slope[off[v] + j] == -1) == (u in clocks)
                if u in clocks:
                    assert row == clocks[u]
                assert all(x + gap <= y for x, y in zip(row, row[1:]))


def trips(pair, b, paid, c, r, after=124):
    # First reports through the other sponsor, for the two returns in 125–128.
    home = 0 if pair[0] == 21 else 7
    far = 7 - home
    incoming, outgoing = r[::-1] if not home else r
    for k, (start, _, _) in enumerate(paid[home], 1):
        if not after < (start - k + 1) // 3 <= after + 4:
            continue
        j = bisect_left(outgoing, k) + 1
        n = bisect_left(incoming, j) + 1
        spans = []
        for u, i, v, z in ((home, k, far, j), (far, j, home, n)):
            latest = max(D["options"](paid, u, i, v, z))
            a = paid[u][i - 1][0]
            m = paid[v][z - 1][0]
            t = G["turns"](b[u])
            launch = t[bisect_left(t, a) + latest - 1]
            paths = R["paths"](paid, u, launch, v, m)
            assert paths and all(len(p) == 5 for p in paths)
            spans.append((latest, c[v][m] - c[u][launch]))
        yield (c[home][paid[home][n - 1][0]] - c[home][start]) // 6000, *spans


def split(b, paid, rows, source, g):
    for i, j in ((0, 7), (7, 0)):
        ta, tb = G["turns"](b[i]), G["turns"](b[j])
        a = bisect_left(tb, R["first"](paid, i, ta[0])[j])
        z = bisect_left(ta, R["first"](paid, j, tb[149])[i]) - 149
        assert 0 < a <= 9 and 0 < z <= 6
    key = source, g[0]
    assert [(t, i, j, (x + y) // 2000) for t, (i, x), (j, y) in rows] == {
        (0, 2): [(5, 1, 1, 11), (7, 1, 1, 17)],
        (0, 1): [(7, 1, 3, 11), (8, 2, 3, 11)],
        (1, 2): [(5, 1, 1, 11), (8, 1, 3, 14)],
        (1, 1): [(8, 1, 1, 20), (11, 1, 3, 23)],
    }[key]
    assert all((x + y) % 2000 == 0 for _, (_, x), (_, y) in rows)


def five(pair, b, paid, rows, source, rev):
    # First return contact after the sponsor has paid its 149th intake.
    far, relay = (7, 4) if pair[0] == 21 else (0, 1)
    cut = [r for r, v, _ in paid[relay] if v == far][148]
    stop = next(r for r, v, j in paid[far] if v == relay and j > cut)
    turns = G["turns"](b[far])
    arrival = bisect_left(turns, stop)
    assert 149 <= arrival <= 151
    a = {bisect_left(turns, r) for r, _, _ in paid[far]}
    bits = tuple(int(i in a) for i in range(152, 160))
    assert bits[:4] == bits[4:] and sum(bits) == 4
    assert (bits[:2] == bits[2:4]) == (source == 0)
    out = 10000 - 500 * rev
    if far == 0:
        out = 22000 - out
    assert rows == [(7, (2, out), (2, 22000 - out)), (8, (3, out), (2, 22000 - out))]
    return arrival


def check():
    counts = Counter()
    short = Counter()
    arrivals = Counter()
    for label, hash_ in (
        ("pulse", run_path(str(HERE / "second.py"))["SHA"]),
        ("split", S["SHA"]),
        ("nine", run_path(str(HERE / "nine.py"))["SHA"]),
        ("visits/sales", run_path(str(HERE / "visits/check.py"))["DIGEST"]["sales"]),
        (
            "visits/books",
            "e2506589d6a11c93ca070611bb5d0a63174f3c3aab9918c84853d9e7001e4bdc",
        ),
    ):
        raw = decompress((HERE / (label + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == hash_
        for record in json.loads(raw):
            if label == "visits/sales":
                record = record[:-1]
            pr, pair, h, first, *rest, words, r = record
            b = tuple(map(bytes.fromhex, words))
            paid = D["routes"](pr, b)
            t, rev, _ = P["read_order"](b[4])
            assert rev == pr and t <= 8
            assert h[0] == 0 and h[7] == 1
            lead = 5000 + 500 * int(rev) - 6000 * int(first == 19)
            c = G["clocks"](b, lead)
            paired(b, paid, c)
            counts[label] += 1
            if R["short"](paid, [G["turns"](x) for x in b], 0):
                short[label] += 1
            u, g = rest[:2]
            if label in ("nine", "pulse") or (label == "visits/books" and g != 5):
                continue
            assert S["C"]["reports"](pr, b) == r
            rows = sorted(trips(pair, b, paid, c, r))
            if label == "visits/sales":
                later = sorted(trips(pair, b, paid, c, r, 140))
                out = 10000 - 500 * rev
                if pair[0] == 10:
                    out = 22000 - out
                assert later == [
                    (7, (2, out), (2, 22000 - out)),
                    (8, (3, out), (2, 22000 - out)),
                ]
                continue
            if label == "split":
                split(b, paid, rows, pair.index(u), g)
            else:
                k = five(pair, b, paid, rows, pair.index(u), rev)
                arrivals[k] += 1
        print(label, counts[label], short[label], flush=True)
    assert counts == {
        "pulse": 360,
        "split": 80,
        "visits/books": 520,
        "visits/sales": 160,
        "nine": 280,
    }
    assert all(short[name] for name in counts)
    assert arrivals == {149: 252, 150: 72, 151: 36}
    print("First return after intake 149", arrivals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
