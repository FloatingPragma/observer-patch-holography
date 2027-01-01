"""Count local replies on two nested forks after one Level 2 opening deposit."""

from collections import Counter, defaultdict
from dataclasses import replace
from hashlib import sha256
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "forks.json.gz"
DIGEST = "ff0f383c774e98141a24d93b12e2a39fb3c849f08b9ee7a4641007f3469363f1"
SEEDS = (1477, 1901, 2026, 2)
DEPOSIT, X = 10800, 640
DOORS = {
    12: (X, X, 25),
    25: (12, X, 2),
    2: (25, 7, X),
    7: (2, X, 0),
    0: (33, 7, 65),
    65: (0, X, X),
    33: (96, 38, 0),
    96: (X, X, 33),
    38: (X, X, 33),
}
SITES = tuple(DOORS)
TREE = SITES[3:]


def acquire(amount=DEPOSIT, seeds=SEEDS, *, doors=DOORS):
    import numpy as np

    folder = next(p for p in HERE.parents if (p / "service.c").exists())
    sys.path.insert(0, str(folder))
    from opening import prepare
    from engine import Settlement

    sites = tuple(doors)
    ids = list(sites)
    rows = []
    for seed, reverse in product(seeds, (False, True)):
        a = prepare(2, seed=seed, reverse_priority=reverse)
        assert a.active[ids].all() and a.sink == X
        active = np.zeros_like(a.active)
        active[ids] = True
        near = np.full_like(a.near, X)
        priority = np.full_like(a.priority, -1)
        for u in sites:
            near[u] = [v if v in doors else X for v in a.near[u]]
            assert tuple(near[u]) == doors[u]
            peers = [v for v in a.priority[u] if v in doors]
            priority[u, : len(peers)] = peers
        stock = active.astype(np.int32)
        stock[12] += amount
        mask = np.zeros_like(a.mask)
        mask[12] = 1
        opening = replace(
            a, active=active, near=near, priority=priority, stock=stock, mask=mask
        )
        bank = Settlement(opening).advance()
        other = Settlement(opening).advance(reverse=True)
        assert (
            bank.settled
            and other.settled
            and np.array_equal(other.tape, bank.tape)
            and bank.stock[X] == amount
            and np.all(bank.stock[ids] == 1)
        )
        rows.append(
            [
                seed,
                reverse,
                priority[ids].tolist(),
                a.hand[ids].tolist(),
                [bank.words(u).tobytes().hex() for u in sites],
            ]
        )
    return json.dumps(rows, separators=(",", ":")).encode()


def trip(h, root):
    """Start at root. Stop on reaching its parent or any outside door."""
    hand = dict(zip(TREE[TREE.index(root) :], h, strict=True))
    path = []
    u = root
    while u in hand:
        k = hand[u] = (hand[u] + 1) % 3
        path.append((u, k))
        assert len(path) <= 11
        u = DOORS[u][k]
    return tuple(hand.values()), tuple(path), u


def cycles(root, number, period):
    sites = TREE[TREE.index(root) :]
    legal = set()
    longest = 0
    for h in product(range(3), repeat=len(sites)):
        longest = max(longest, len(trip(h, root)[1]))
        pay = {u: DOORS[u][k] for u, k in zip(sites, h, strict=True)}
        if all(pay.get(v) != u for u, v in pay.items()):
            legal.add(h)
    if root == 7:
        assert longest == 11
    orbits = []
    while legal:
        h = min(legal)
        orbit = []
        while h in legal:
            legal.remove(h)
            orbit.append(h)
            h = trip(h, root)[0]
        assert h == orbit[0] and len(orbit) == period
        orbits.append(set(orbit))
    assert len(orbits) == number
    return orbits


def replay(row, seed, reverse, amount=DEPOSIT, *, doors=DOORS):
    sites = tuple(doors)
    assert row[:2] == [seed, reverse]
    peers, hands, archive = (dict(zip(sites, col, strict=True)) for col in row[2:])
    words = {u: bytes.fromhex(w) for u, w in archive.items()}
    for u in sites:
        assert sorted(v for v in peers[u] if v != -1) == sorted(
            v for v in doors[u] if v != X
        )
        assert hands[u] in range(3)
    made = {u: bytearray() for u in sites}
    extra = Counter({12: amount})
    lane = 0
    while extra[X] < amount:
        received = defaultdict(list)
        for u in sites:
            if u % 2 != lane:
                continue
            if u != 12:
                assert extra[u] <= 2 if u in (25, 2) else extra[u] <= 1
            for _ in range(min(extra[u], 3)):
                k = hands[u]
                hands[u] = (k + 1) % 3
                made[u].append(8 + k)
                v = doors[u][k]
                extra[u] -= 1
                extra[v] += 1
                if v != X:
                    received[v].append(peers[v].index(u))
        for v, ranks in received.items():
            made[v].extend(11 + k for k in sorted(ranks))
        lane = 1 - lane
    assert extra == Counter({X: amount}) and made == words
    return peers, words


def turns(v, who, count, position, peers, words):
    """One observer reads only its own signed record from a specified cut."""
    a, b, p = who
    i = position[v] + 1
    while words[v][i] != 8 + DOORS[v].index(a):
        i += 2
    assert i <= position[v] + 5 and words[v][i - 2] == 8 + DOORS[v].index(p)
    data = []
    for _ in range(count):
        pair = []
        for child in who:
            assert words[v][i] == 8 + DOORS[v].index(child)
            if child != p:
                origin = peers[v][words[v][i + 1] - 11]
                assert origin in (p, child)
                pair.append(origin == child)
            i += 2
        data.append(tuple(pair))
    return data


def decoder(orbits):
    """Use only the response from 33 on each successive complete turn at 0."""
    table, short = {}, defaultdict(set)
    for orbit in orbits:
        h = min(orbit)
        bits = []
        for _ in range(7):
            h, _, exit_at = trip(h, 33)
            bits.append(int(exit_at == 0))
        bits *= 2
        aligned = int(any(bits[j] == bits[j + 1] == 1 for j in range(7)))
        for i in range(7):
            window = tuple(bits[i : i + 6])
            assert table.setdefault(window, aligned) == aligned
            short[window[-5:]].add(aligned)
    assert len(table) == 14
    assert {w for w, js in short.items() if len(js) == 2} == {
        (1, 0, 0, 1, 0),
        (0, 1, 0, 0, 1),
    }
    return table


def phase(h):
    # Count the unmatched issue to 96 if 33 is partway through its turn.
    return (h[-2] - h[-1] - (h[-3] == 0)) % 3


def census(orbits):
    by_phase = {phase(min(t)): t for t in orbits}
    assert set(by_phase) == {0, 1, 2}
    inside = None
    for d, t in by_phase.items():
        assert {phase(h) for h in t} == {d}
        pair = Counter(h[:2] for h in t)
        assert pair == {
            (a, b): (12, 21, 14)[b]
            for a, b in product(range(3), repeat=2)
            if (a, b) != (2, 1)
        }
        reports = Counter(h[:-2] for h in t)
        if inside is None:
            inside = reports
        assert reports == inside
        assert (
            tuple(sum(h[-1] == j for h in t) for j in range(3))
            == [
                (54, 33, 33),
                (33, 54, 33),
                (54, 54, 12),
            ][d]
        )
    # Two offsets suffice. With only the first, two components can pass.
    assert len(by_phase[0] | by_phase[1]) == 240
    assert len(set.union(*by_phase.values())) == 360


def compare(peers, words, orbits, table):
    replies = []
    for item in words[2]:
        if item == 9:
            replies.append(False)
        if item == 11 + peers[2].index(7):
            assert not replies[-1]
            replies[-1] = True
    assert len(replies) >= 480
    place = Counter()
    last = {u: None for u in TREE}
    local = {}
    for i, bit in enumerate(replies):
        if i == 120:
            mark = place.copy()
        prev, u = 2, 7
        while u in last:
            if 120 <= i < 480 and (prev, u) in ((2, 7), (7, 0), (0, 33)):
                h = tuple(last[v] for v in TREE[TREE.index(u) :])
                assert None not in h
                local.setdefault(u, []).append(h)
            j = place[u]
            receipt, issue = words[u][j : j + 2]
            assert receipt == 11 + peers[u].index(prev) and 8 <= issue <= 10
            place[u] += 2
            last[u] = issue - 8
            prev, u = u, DOORS[u][last[u]]
        assert bit == (u == 2)
    assert all(place[v] == len(words[v]) for v in TREE)
    orbit_ids = []
    for v, period, repeats in ((7, 120, 3), (0, 47, 3), (33, 7, 9)):
        data = local[v]
        assert len(data) == period * repeats and data == data[:period] * repeats
        assert all(trip(h, v)[0] == nxt for h, nxt in zip(data, data[1:] + data[:1]))
        orbit_ids.append(orbits[v].index(set(data)))
    upper = turns(0, (65, 33, 7), 42, mark, peers, words)
    lower = turns(33, (96, 38, 0), 18, mark, peers, words)
    assert upper == upper[:21] * 2 and lower == lower[:3] * 6
    assert Counter(upper[:21]) == {(0, 0): 8, (0, 1): 6, (1, 0): 4, (1, 1): 3}
    assert [sum(col) for col in zip(*lower[:3])] == [1, 1]
    joint = sum(all(pair) for pair in lower[:3])
    lag = phase(local[7][0])
    assert all(phase(h) == lag for h in local[7])
    for start in range(0, 15, 3):
        cross = [
            sum(lower[i][0] and lower[i + s][1] for i in range(start, start + 3))
            for s in range(3)
        ]
        assert cross == [int(lag == s) for s in range(3)]
    assert joint == (lag == 0)
    flags = tuple(b for a, b in upper)
    assert all(table[flags[i - 6 : i]] == joint for i in range(6, len(flags) + 1))
    # All cyclic upper readings, with no access to which lower leaf replied.
    word = tuple(upper[:21])
    rotations = frozenset(word[i:] + word[:i] for i in range(21))
    assert len(rotations) == 21
    return len(replies), tuple(orbit_ids), joint, rotations


def bare():
    """Predict 33's actual door from the time between answers at 0."""
    from runpy import run_path

    e = run_path(str(HERE / "entries.py"))
    data = gzip.decompress(e["OUT"].read_bytes())
    assert sha256(data).hexdigest() == e["DIGEST"]
    lags = {1477: 1, 1901: 2, 2026: 0}
    for row, case in zip(json.loads(data), e["cases"](), strict=True):
        if case[2] != "bare":
            continue
        words, peers = e["replay"](row, case)
        pairs = turns(0, (65, 33, 7), 60, {0: 120}, peers, words)
        lag = lags[case[0]]
        assert pairs == pairs[:3] * 20
        assert [
            sum(pairs[i][0] and pairs[i + s][1] for i in range(3)) for s in range(3)
        ] == [int(s == lag) for s in range(3)]
        # Validate on later launches. 33 has no other working inlet.
        n = checks = 0
        book = words[0]
        for i in range(1, len(book), 2):
            if book[i] != 8:
                continue
            n += 1
            if i > 120 and peers[0][book[i - 1] - 11] == 65:
                assert book[i - 3] == 11 + peers[0].index(7) and book[i - 2] == 10
                assert words[33][2 * n - 1] == 8 + (2 - lag) % 3
                checks += 1
        assert checks >= 20 and len(words[33]) == 2 * n


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    bare()
    raw = gzip.decompress(ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:] == ["--acquire"]:
        assert acquire() == raw
    else:
        assert not sys.argv[1:]
    orbits = {v: cycles(v, 3, n) for v, n in ((7, 120), (0, 47), (33, 7))}
    census(orbits[7])
    table = decoder(orbits[33])
    seen = {}
    for row, (seed, rev) in zip(
        json.loads(raw), product(SEEDS, (False, True)), strict=True
    ):
        if not rev:
            original = row
        else:
            assert row[3] == original[3]
            for x, y in zip(original[2], row[2], strict=True):
                assert [u for u in x if u != -1] == [u for u in reversed(y) if u != -1]
        data = compare(*replay(row, seed, rev), orbits, table)
        assert seen.setdefault(seed, data) == data
    for seed, (entries, ids, joint, _) in seen.items():
        print(seed, entries, ids, joint)
    for i in range(3):
        assert {ids[i] for n, ids, joint, _ in seen.values()} == {0, 1, 2}
    assert [joint for n, ids, joint, _ in seen.values()] == [0, 0, 0, 1]
    assert [phase(min(orbits[7][ids[0]])) for _, ids, _, _ in seen.values()] == [
        1,
        2,
        2,
        0,
    ]
    assert seen[1477][1] != seen[1901][1]
    assert seen[1477][3] == seen[1901][3] == seen[2026][3]
    assert seen[1477][3].isdisjoint(seen[2][3])
    print("8 banks. 120 of 360, 47 of 141, 7 of 21. Product at 0 only.")


if __name__ == "__main__":
    main()
