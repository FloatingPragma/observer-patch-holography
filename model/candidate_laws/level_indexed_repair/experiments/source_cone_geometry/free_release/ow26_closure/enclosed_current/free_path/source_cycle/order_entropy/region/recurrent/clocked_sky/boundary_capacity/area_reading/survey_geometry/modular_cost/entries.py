"""A single initial deposit samples all four-home openings on an observer's clock."""

from collections import Counter, defaultdict
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "entries.json.gz"
DIGEST = "d1a86d4d8e33dd1edcefb729f627ee3a875d53f960321d6e3907268b0db77ffe"
START = (12, 25, 2)
CORE = (0, 7, 33, 65)
REGION = CORE + (38,)
DEPTH = 10800
SEEDS = (1477, 1901, 2026)
DOORS = {
    0: (33, 7, 65),
    7: (2, 640, 0),
    33: (640, 38, 0),
    65: (0, 640, 640),
    38: (640, 640, 33),
}


def cases():
    for seed, reverse in product(SEEDS, (False, True)):
        for kind in ("full", "short", "bare"):
            feed = START[1:] if kind == "short" else START
            yield seed, reverse, kind, feed + (CORE if kind == "bare" else REGION)


def acquire(preparations=None):
    import numpy as np

    folder = next(p for p in HERE.parents if (p / "service.c").exists())
    sys.path.insert(0, str(folder))
    from opening import prepare
    from engine import Settlement

    rows = []
    for seed, reverse, kind, sites in cases() if preparations is None else preparations:
        a = prepare(2, seed=seed, reverse_priority=reverse)
        ids = list(sites)
        assert a.active[ids].all() and a.sink == 640
        active = np.zeros_like(a.active)
        active[ids] = True
        near = np.full_like(a.near, a.sink)
        priority = np.full_like(a.priority, -1)
        for u in sites:
            near[u] = [v if v in sites else a.sink for v in a.near[u]]
            peers = [int(v) for v in a.priority[u] if v in sites]
            priority[u, : len(peers)] = peers
        stock = active.astype(np.int32)
        stock[sites[0]] += DEPTH
        mask = np.zeros_like(a.mask)
        mask[sites[0]] = 1
        opening = replace(
            a, active=active, near=near, priority=priority, stock=stock, mask=mask
        )
        bank = Settlement(opening).advance()
        assert (
            bank.settled and bank.stock[640] == DEPTH and np.all(bank.stock[ids] == 1)
        )
        other = Settlement(opening).advance(reverse=True)
        assert other.settled and np.array_equal(other.tape, bank.tape)
        rows.append(
            [
                seed,
                reverse,
                kind,
                near[ids].tolist(),
                priority[ids].tolist(),
                a.hand[ids].tolist(),
                [bank.words(u).tobytes().hex() for u in ids],
            ]
        )
    return json.dumps(rows, separators=(",", ":")).encode()


def move(last, sites=REGION):
    h = dict(zip(sites, last, strict=True))
    u = 7
    route = []
    while u in h:
        h[u] = (h[u] + 1) % 3
        route.append((u, h[u]))
        u = DOORS[u][h[u]]
        assert len(route) <= 9
    return tuple(h.values()), tuple(route), u == 2


def trees(sites):
    def valid(q):
        h = dict(zip(sites, q, strict=True))
        for i, k in h.items():
            j = DOORS[i][k]
            if j in h and DOORS[j][h[j]] == i:
                return False
        return True

    return {q for q in product(range(3), repeat=len(sites)) if valid(q)}


def cycles(sites):
    left = trees(sites)
    tours = []
    while left:
        q = min(left)
        orbit = []
        while q in left:
            orbit.append(q)
            left.remove(q)
            q = move(q, sites)[0]
        assert q == orbit[0]
        tours.append(orbit)
    return tours


def previous(tour, k):
    bits = [move(q)[2] for q in tour]
    return [
        tuple(bits[i - k : i] if i >= k else bits[i - k :] + bits[:i])
        for i in range(len(tour))
    ]


def decoder(tour, n, f):
    short = previous(tour, n - 1)
    words = previous(tour, n)
    cols = [f(q) for q in tour]
    assert len(set(zip(short, cols))) > len(set(short))
    result = dict(zip(words, cols, strict=True))
    assert [result[w] for w in words] == cols
    return result


def calibrate():
    assert [len(t) for t in cycles(CORE)] == [18] * 3
    (tour,) = cycles(REGION)
    assert len(tour) == 141
    lengths = Counter()
    for q in product(range(3), repeat=5):
        for i in range(9):
            if q in tour:
                lengths[i] += 1
                break
            q = move(q)[0]
    assert sum(lengths.values()) == 243 and max(lengths) == 8
    assert all(
        {u for q in (tour + tour)[i : i + 18] for u, k in move(q)[1]} == set(REGION)
        for i in range(141)
    )
    assert max(len(move(q)[1]) for q in tour) == 9
    assert len(set(previous(tour, 57))) == 140 and len(set(previous(tour, 58))) == 141
    return (
        decoder(tour, 30, lambda q: q[-1] != 2),
        decoder(tour, 48, lambda q: q[-1]),
        decoder(tour, 58, lambda q: q),
        decoder(tour, 58, lambda q: move(q)[2]),
    )


def replay(row, case):
    """Reproduce every issue and prioritized intake with one plus deposit."""
    seed, reverse, kind, sites = case
    assert row[:3] == [seed, reverse, kind]
    near, inlets, first, words = (
        {u: items for u, items in zip(sites, col, strict=True)} for col in row[3:]
    )
    edges = {12: (640, 640, 25), 25: (12, 640, 2), 2: (25, 7, 640), **DOORS}
    for u in sites:
        assert near[u] == [v if v in sites else 640 for v in edges[u]]
        assert sorted(v for v in near[u] if v != 640) == sorted(
            j for j in inlets[u] if j != -1
        )
        assert first[u] in range(3)
        assert all(u % 2 != v % 2 and u in near[v] for v in near[u] if v != 640)
    words = {u: bytes.fromhex(w) for u, w in words.items()}
    made = {u: bytearray() for u in sites}
    extra = Counter({sites[0]: DEPTH})
    lane = step = 0
    last_launch = -10
    while extra[640] < DEPTH:
        received = defaultdict(list)
        for u in sites:
            if u % 2 != lane:
                continue
            for _ in range(min(extra[u], 3)):
                k = first[u]
                first[u] = (k + 1) % 3
                made[u].append(8 + k)
                v = near[u][k]
                if (u, v) == (2, 7) and kind != "short":
                    assert step - last_launch >= 10
                    last_launch = step
                extra[u] -= 1
                extra[v] += 1
                if v != 640:
                    received[v].append(inlets[v].index(u))
        for v, ranks in received.items():
            made[v].extend(11 + k for k in sorted(ranks))
        lane = 1 - lane
        step += 1
    assert made == words and extra == Counter({640: DEPTH})
    return words, inlets


def forecast(words, inlets, readers, bare):
    """Use only 2's payments to 7 and intake from 7."""
    bits = []
    answer = 11 + inlets[2].index(7)
    for item in words[2]:
        if item == 9:
            bits.append(False)
        if item == answer:
            assert not bits[-1]
            bits[-1] = True
    forecasts = []
    if not bare:
        for i in range(66, len(bits)):
            forecasts.append(
                tuple(
                    d[tuple(bits[i - k : i])]
                    for d, k in zip(readers, (30, 48, 58, 58), strict=True)
                )
            )
    return bits, forecasts


def compare(words, inlets, readers, bare):
    bits, predictions = forecast(words, inlets, readers, bare)
    sites = CORE if bare else REGION
    last = {u: None for u in sites}
    place = Counter()
    samples = []
    for i, bit in enumerate(bits):
        q = tuple(last.values())
        path = []
        prev, u = 2, 7
        while u in last:
            j = place[u]
            rec, pay = words[u][j : j + 2]
            place[u] += 2
            assert rec == 11 + inlets[u].index(prev) and 8 <= pay <= 10
            last[u] = pay - 8
            path.append((u, last[u]))
            prev, u = u, DOORS[u][last[u]]
        assert bit == (u == 2)
        if i >= 66:
            assert None not in q
            assert move(q, sites) == (tuple(last.values()), tuple(path), bit)
            if not bare:
                assert predictions[i - 66] == (q[-1] != 2, q[-1], q, bit)
            samples.append((q, path, bit))
    assert all(place[u] == len(words[u]) for u in sites)
    n = 18 if bare else 141
    assert len(samples) >= 3 * n
    assert samples[n:] == samples[:-n]
    assert {x[0] for x in samples[:n]} in [set(t) for t in cycles(sites)]
    if not bare:
        measure(samples[:n])
    return len(predictions), (0 if bare else compare_local(words, inlets, samples))


def local_reader():
    """At every issue to 33 use only receipt flags at 0, including launch."""
    (tour,) = cycles(REGION)
    flags = []
    table = {}
    short = set()
    seen = Counter()
    for lap in range(2):
        for q in tour:
            _, path, bit = move(q)
            sender = 2
            for i, (v, k) in enumerate(path):
                if v == 0:
                    flags.append(sender == 33)
                    if lap and k == 0:
                        returns = (33, 2) in path[i + 1 :]
                        assert returns == bit
                        seen[bit] += 1
                        assert table.setdefault(
                            tuple(flags[-21:]), (path[i:], bit)
                        ) == (path[i:], bit)
                        short.add((tuple(flags[-20:]), bit))
                sender = v
    assert seen == {True: 9, False: 15}
    assert len({w for w, b in short}) < len(short)
    return table


def compare_local(words, inlets, samples):
    table = local_reader()
    flags = []
    predictions = {}
    for i, (r, k) in enumerate(zip(words[0][::2], words[0][1::2], strict=True)):
        flags.append(r == 11 + inlets[0].index(33))
        if i >= 92 and k == 8:
            predictions[i] = table[tuple(flags[-21:])]
    offset = len(flags) - sum(u == 0 for _, path, _ in samples for u, k in path)
    assert offset <= 72
    found = 0
    for q, path, bit in samples:
        for j, (u, k) in enumerate(path):
            if u != 0:
                continue
            if k == 0 and offset >= 92:
                assert predictions[offset] == (tuple(path[j:]), bit)
                if offset + 1 < len(flags):
                    assert flags[offset + 1] == bit
                found += 1
            offset += 1
    assert found == len(predictions) and found >= 48
    return found


def measure(samples):
    counts = Counter((u, DOORS[u][k]) for _, path, _ in samples for u, k in path)
    assert [
        sum(1 for _, path, _ in samples for v, k in path if u == v) for u in REGION
    ] == [72, 165, 27, 24, 9]
    a, b, c = [{q[:-1]: bit for q, _, bit in samples if q[-1] == j} for j in range(3)]
    assert a.keys() == b.keys() == trees(CORE) and len(c) == 33
    assert [sum(r.values()) for r in (a, b, c)] == [21, 24, 10]
    assert {q for q in a if a[q] != b[q]} == {(2, 1, 0, 1), (2, 1, 0, 2), (1, 1, 0, 2)}
    assert [sum(len(p) for q, p, bit in samples if q[-1] == j) for j in range(3)] == [
        111,
        120,
        66,
    ]
    for r in (a, b):
        assert Counter(q[:2] for q in r) == {
            (k, j): [6, 9, 6][k]
            for k, j in product(range(3), repeat=2)
            if (k, j) != (1, 2)
        }
    assert Counter(q[:2] for q, _, _ in samples) == {
        (k, j): [15, 24, 16][k]
        for k, j in product(range(3), repeat=2)
        if (k, j) != (1, 2)
    }
    cuts = 0
    for mask in product((False, True), repeat=len(REGION)):
        inside = {u for u, keep in zip(REGION, mask, strict=True) if keep}
        if 7 not in inside:
            continue
        reached = {7}
        for _ in REGION:
            reached |= {v for u in reached for v in DOORS[u] if v in inside}
        if reached != inside:
            continue
        cuts += 1
        totals = Counter(
            tuple(k for u, k in zip(REGION, q, strict=True) if u in inside)
            for q, _, _ in samples
        )
        for sig, n in totals.items():
            left, right = n, max(totals.values())
            for u, k in zip((u for u in REGION if u in inside), sig, strict=True):
                v = DOORS[u][k]
                if v in REGION and v not in inside:
                    left *= counts[u, v]
                    right *= counts[u, v] - counts[v, u]
            assert left == right
    assert cuts == 7


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = gzip.decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    if sys.argv[1:] == ["--acquire"]:
        assert acquire() == data
    else:
        assert not sys.argv[1:]
    readers = calibrate()
    n = local = 0
    for row, case in zip(json.loads(data), cases(), strict=True):
        seed, reverse, kind, _ = case
        words, inlets = replay(row, case)
        doubles = sum(i >= 11 and j >= 11 for i, j in zip(words[7], words[7][1:]))
        short = kind == "short"
        idx = SEEDS.index(seed)
        assert doubles == ([44, 44, 46][idx] if short else 0)
        assert (
            words[2].count(9) == ([1582, 1581, 1581] if short else [604, 603, 604])[idx]
        )
        if not short:
            tests, here = compare(words, inlets, readers, kind == "bare")
            n += tests
            local += here
    assert n == 3226 and local == 430
    print("0 at launch", local)
    print(
        "18 banks, 3226 predictions at 2, 141 entries, 7 connected cuts, 3 split replies"
    )


if __name__ == "__main__":
    main()
