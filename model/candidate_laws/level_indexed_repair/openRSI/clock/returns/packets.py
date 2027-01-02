"""Replay marks delivered to 21 and 38 in the bounded 1486 clock comparison."""

from collections import Counter, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

EX = (
    Path(__file__).resolve().parents[3]
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch"
    / "transfer/list/click/arms/twins/exchange"
)
P = run_path(str(EX / "fit.py"))["P"]
IDS = P["IDS"]
ARCHIVES = {
    "three_probes": "ec793243d16c64834f19534a16434c611ad754874425d0d611317b6e80b870a0",
    "three_clocks": "6fa00571a336c5131bd9e06b7784cd396ab555a4e3786670044655e5656b2adf",
    "uneven": "20e2b152ef0fb9f64a959fd2a64b6e541d6481a198e2b2f066669d0174c58460",
    "two_readings": "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5",
}


def books(row):
    slots = P["slots"](row[0])
    return {
        u: tuple(
            slots[u][op - 3] if op >= 3 else -P["NEAR"][i][op]
            for op in bytes.fromhex(row[7][i])
        )
        for i, u in enumerate(IDS)
    }


def marks(row, words):
    # Only local predecessor and directed occurrence. A worker consumes
    # the next record as soon as the matching issue, if any, is known.
    flows = {(u, v): deque() for u in IDS for v in IDS}
    pos = dict.fromkeys(IDS, 0)
    known = dict.fromkeys(IDS, (0, 0))
    raw = {u: [] for u in IDS}
    maxima = {u: [] for u in IDS}
    remaining = sum(map(len, words.values()))
    while remaining:
        start = remaining
        for u, w in words.items():
            i = pos[u]
            while i < len(w):
                v = w[i]
                if v > 0:
                    if not flows[v, u]:
                        break
                    x, y = flows[v, u].popleft()
                    raw[u].append((x, y))
                    j = len(raw[u])
                    a, b = known[u]
                    known[u] = (
                        j if u == 19 else max(a, x),
                        j if u == 40 else max(b, y),
                    )
                    maxima[u].append(known[u])
                elif v != -42:
                    flows[u, -v].append(known[u])
                i += 1
                remaining -= 1
            pos[u] = i
        assert remaining < start
    assert not any(flows.values())
    assert [v for _, v in maxima[19]] == row[8][0]
    assert [u for u, _ in maxima[40]] == row[9][0]
    return raw, maxima


def early(row, w):
    # Inclusive ending entry, preceding contact itself excluded.
    def span(u, v, m):
        i, j = [i + 1 for i, x in enumerate(w[u]) if x == v][m - 1 : m + 1]
        assert all(not i <= pos < j for site, pos, _ in row[6] if site == u)
        return Counter(w[u][i:j])

    s = row[1]
    m = 11 + s
    assert span(21, -8, m) == span(21, -8, m + 1) == Counter((8, 8, 38, -8, -38, -42))
    extra = Counter((-3, 19)) if row[0] else Counter((-3, 19, 3))
    assert span(8, 21, m + 1) == span(8, 21, m) + extra
    assert span(8, 19, 2) == Counter((-3, 19))
    assert span(19, -8, 1) == span(19, -8, 2) == Counter((-42, -42, -8))
    assert span(8, 19, 1) == Counter((-21, 19))


def repeated(row, u, word, raw, maxima):
    p = row[0]
    (grant,) = [i for v, i, n in row[6] if v == u and n == 1]
    details = []
    c = 0
    stock = 1
    for i, op in enumerate(word):
        c += op > 0
        stock += (1 if op > 0 else -1) + (i == grant)
        frame = raw[c - 1] if op > 0 else maxima[c - 1]
        details.append((op, stock, c, frame, maxima[c - 1]))
    for contact, first in (
        ((-38, 144), (38, 146 - int(p))) if u == 21 else ((-21, 145), (21, 144))
    ):
        i, j, k = [index for index, x in enumerate(word) if x == contact][48:51]
        assert grant < i and j - i == k - j == 6
        assert details[i][2] == first
        for m in range(i, j + 1):
            op, s, c, (x, y), (a, b) = details[m]
            assert details[m + 6] == (op, s, c + 3, (x + 2, y + 2), (a + 2, b + 2))
    return sum(op > 0 for op in word[:grant])


def inspect(row, totals):
    w = books(row)
    early(row, w)
    raw, maximum = marks(row, w)
    s = row[1]
    k = 42 + 2 * s
    z = row[8][0][k - 1] - (k - 2)
    assert z in (0, 1)
    j = 63 + 3 * s
    expected = (k - 1, k - 2 + z)
    for u, v, shift in ((21, 8, 33), (38, 21, 32)):
        g = repeated(row, u, w[u], raw[u], maximum[u])
        assert g + shift == j
        event = [i for i, x in enumerate(w[u]) if x > 0][j - 1]
        assert w[u][event] == v and raw[u][j - 1] == expected
        if u == 21:
            assert maximum[u][j - 1] == expected
            assert w[u][event + 1] == -38
            ordinal = w[u][: event + 2].count(-38)
        else:
            assert w[u][: event + 1].count(21) == ordinal == 22 + s
    totals["Z", z] += 1
    totals["after max", int(maximum[38][j - 1][0] == maximum[38][j - 1][1]) != z] += 1
    totals["reports"] += len(row[8][0]) + len(row[9][0])
    return z, {u: raw[u] for u in (21, 38)}, {u: maximum[u] for u in (21, 38)}


def compare(row, other, bright, blank, totals):
    assert bright[0] == 1 and blank[0] == 0
    p, s = row[:2]
    j = 63 + 3 * s
    for u, ds in ((21, [j, j + 1 + int(p)]), (38, [j])):
        i = IDS.index(u)
        assert row[7][i] == other[7][i]
        assert [x for x in row[6] if x[0] == u] == [x for x in other[6] if x[0] == u]
        for kind in (1, 2):
            diffs = [
                c
                for c, (x, y) in enumerate(
                    zip(bright[kind][u], blank[kind][u], strict=True), 1
                )
                if x != y
            ]
            expected = ds if kind == 1 else ([j] if p else ds) if u == 21 else []
            assert diffs == expected
    totals["last differing packet", s, 147 - j] += 1


def check():
    totals = Counter()
    for name, digest in ARCHIVES.items():
        data = decompress((EX / (name + ".json.gz")).read_bytes())
        assert sha256(data).hexdigest() == digest
        rows = json.loads(data)
        panel = {tuple(row[:6]): row for row in rows}
        assert len(rows) == len(panel)
        info = {key: inspect(row, totals) for key, row in panel.items()}
        if name in ("three_probes", "uneven"):
            for key, row in panel.items():
                if info[key][0]:
                    alt = (*key[:5], "0" + key[5][1:])
                    compare(row, panel[alt], info[key], info[alt], totals)
        print(name, len(rows), flush=True)
    print(dict(totals))
    assert totals == {
        ("Z", 0): 688,
        ("Z", 1): 304,
        "reports": 201792,
        ("after max", False): 336,
        ("after max", True): 656,
        ("last differing packet", 0, 84): 48,
        ("last differing packet", 7, 63): 48,
        ("last differing packet", 3, 75): 32,
        ("last differing packet", 11, 51): 32,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
