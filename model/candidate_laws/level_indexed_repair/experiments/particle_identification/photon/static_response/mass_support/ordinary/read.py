"""Independently check the directed totals and four ordered single-release books."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
from runpy import run_path
from struct import iter_unpack

HERE = Path(__file__).resolve().parent
GRID = run_path(str(HERE.parents[3] / "levels.py"))
K = 300000
SITES = 2 * 20 * 4**5


def levels():
    peers = {}
    for u in range(SITES):
        if not GRID["drains"](5, u):
            peers[u] = tuple(GRID["door"](5, u, k)[0] for k in range(3))
    assert len(peers) == 40800
    assert all(u in peers[v] for u in peers for v in peers[u] if v in peers)
    return peers


def distance(peers):
    queue = deque([0])
    d = {0: 0}
    while queue:
        u = queue.popleft()
        for v in peers[u]:
            if v in peers and v not in d:
                d[v] = d[u] + 1
                queue.append(v)
    assert d.keys() == peers.keys()
    return d


def trace(books, peers):
    pages = {int(u): bytes.fromhex(word) for u, word in books.items()}
    pos = Counter()
    last = {}
    u = 0
    path = [0]
    while u in peers:
        issue = pages[u][pos[u]]
        k = issue % 8
        assert k in range(3)
        if u in last:
            assert k == (last[u] + 1) % 3
        last[u] = k
        pos[u] += 1
        v = peers[u][k]
        if v in peers:
            incoming = sorted(w for w in peers[v] if w in peers)
            receipt = pages[v][pos[v]]
            assert receipt == issue - k + 3 + incoming.index(u)
            pos[v] += 1
            path.append(v)
        u = v
    assert pos == Counter({v: len(w) for v, w in pages.items()})
    return path


def unpack(packet, name, fmt):
    return [x for (x,) in iter_unpack(fmt, bytes.fromhex(packet[name]))]


def counts(packet, peers):
    ready = unpack(packet, "start", "<i")
    issued = list(iter_unpack("<iii", bytes.fromhex(packet["issues"])))
    assert len(ready) == len(issued) == SITES + 1
    received = Counter()
    for u, row in enumerate(issued):
        if u not in peers:
            assert row == (0, 0, 0)
            continue
        turns, extra = divmod(sum(row), 3)
        assert 0 <= ready[u] < 3
        assert row == tuple(turns + ((k - ready[u]) % 3 < extra) for k in range(3))
        for v, count in zip(peers[u], row, strict=True):
            received[v] += count
    assert sum(n for u, n in received.items() if u not in peers) == K
    total = {u: sum(issued[u]) for u in peers}
    assert all(total[u] == received[u] + K * (u == 0) for u in peers)
    for u, neighbors in peers.items():
        diff = sum(total.get(v, 0) for v in neighbors) - 3 * total[u] + 3 * K * (u == 0)
        assert abs(diff) <= 2 * sum(v in peers for v in neighbors)
    for degree in (3, 2):
        u = min(
            v for v, ns in peers.items() if v and sum(w in peers for w in ns) == degree
        )
        s = sum(total.get(w, 0) for w in peers[u])
        print("Local comparison", u, degree, total[u], s, s - degree * total[u])
    return received


def certificates(table, peers, d, counts_by_site):
    unit = 10**12
    for level in ("5", "202"):
        rim = table["rim" + level]
        assert rim["nearest"] == 1
        for row in [*table[level].values(), rim]:
            lower, upper = row["limits"]
            x, y = 3 * lower["green"], 3 * upper["green"]
            assert 0 < x <= y
            assert row["receipts"] == [
                -((lower["error"] - K * x) // unit),
                (K * y + upper["error"]) // unit,
            ]
            assert row["window"] == lower["error"] // x + 1
            assert row["turn"] == (lower["error"] + 2 * unit) // x + 1
            lo, hi = row["receipts"]
            assert row["visits"] == [1 + (lo - 1) // (3 * row["nearest"]), min(hi, K)]
        u = rim["receiver"]
        level = int(level)
        stars = [GRID["door"](level, u, k)[0] for k in range(3)]
        assert sum(GRID["drains"](level, v) for v in stars) == 1
        if level == 5:
            assert (
                u
                == min(
                    (v for v in peers if any(w not in peers for w in peers[v])),
                    key=lambda v: (d[v], v),
                )
                == 4385
            )
            assert (
                rim["receipts"][0] <= counts_by_site[u] == 39105 <= rim["receipts"][1]
            )
        else:
            assert u == 4 * 4**202 + 211 and rim["receipts"][0] // 3 == 13457
        assert rim["turn"] == 287
        print(
            level,
            "minimum paid turns, launches forcing a turn",
            rim["receipts"][0] // 3,
            rim["turn"],
        )


def compare_symbols(packet, shot, path, peers):
    ref = packet["witnesses"][shot]
    alternatives = packet["symbols"][shot]
    assert set(alternatives) == {"0", "8", "16"}
    for bit, books in alternatives.items():
        assert trace(books, peers) == path
        assert books.keys() == ref.keys()
        for u, original in ref.items():
            expected = bytes.fromhex(original)
            assert all(c // 8 == 31 for c in expected)
            assert bytes.fromhex(books[u]) == bytes(
                (c & 7) + 8 * (7 | int(bit)) for c in expected
            )
    for u in ("10368", "39936"):
        if u in ref:
            date = packet["dates_at_cut"][shot][u] + 1
            print(
                "Grant, station, next local receipt, path contacts, incoming bytes",
                shot,
                u,
                date,
                path.index(int(u)),
                [alternatives[str(b)][u][:2] for b in (0, 8, 16)],
            )
            if u == "39936":
                assert (int(shot), date, path.index(int(u))) == (16734, 2417, 3814)
            else:
                assert (int(shot), date, path.index(int(u))) in (
                    (42, 2035, 1460),
                    (298355, 2474, 2266),
                )


def main():
    packet = json.loads(gzip.decompress((HERE / "flights.json.gz").read_bytes()))
    table = json.loads((HERE / "bounds.json").read_text())
    peers = levels()
    d = distance(peers)
    counts_by_site = counts(packet, peers)
    certificates(table, peers, d, counts_by_site)
    visits = bytes.fromhex(packet["visits"])
    lengths = unpack(packet, "length", "<i")
    peak = unpack(packet, "peak", "<H")
    assert len(lengths) == len(peak) == K and len(visits) == 4 * K
    assert sum(lengths) == sum(counts_by_site[u] for u in peers) == 265420699
    assert max(peak) <= max(d.values())
    print("Greatest depth visited, available", max(peak), max(d.values()))
    print(
        "Releases at or beyond 96, 160, 192",
        [sum(x >= r for x in peak) for r in (96, 160, 192)],
    )
    for j, (r, row) in enumerate(table["5"].items()):
        v = row["receiver"]
        assert v == min(u for u in peers if d[u] == int(r)) == packet["targets"][j]
        series = visits[j::4]
        n = K - series.count(0)
        gap = max(map(len, bytes(bool(v) for v in series).split(bytes([1]))))
        assert gap < row["window"]
        print("Observed longest run of misses, guaranteed window", gap, row["window"])
        assert row["visits"][0] <= n <= row["visits"][1]
        assert (
            row["receipts"][0] <= sum(series) == counts_by_site[v] <= row["receipts"][1]
        )
        assert max(series) <= 3 * row["nearest"]
        assert all(not c or p >= int(r) for c, p in zip(series, peak, strict=True))
        print(
            "Receiver, receipts, distinct releases, maximum",
            v,
            sum(series),
            n,
            max(series),
        )
    far = [i for i, c in enumerate(visits[3::4], 1) if c]
    assert set(map(int, packet["witnesses"])) == {
        1,
        far[0],
        far[-1],
        peak.index(max(peak)) + 1,
    }
    for shot, books in packet["witnesses"].items():
        i = int(shot) - 1
        path = trace(books, peers)
        compare_symbols(packet, shot, path, peers)
        reach = max(d[u] for u in path)
        v = next(u for u in path if d[u] == reach)
        assert reach == peak[i] and len(path) == lengths[i] + 1
        assert [path.count(u) for u in packet["targets"]] == list(
            visits[4 * i : 4 * i + 4]
        )
        print(
            "Direct flight, working receipts, depth, witness, first path position",
            shot,
            len(path) - 1,
            reach,
            v,
            path.index(v),
        )


if __name__ == "__main__":
    assert __debug__
    main()
