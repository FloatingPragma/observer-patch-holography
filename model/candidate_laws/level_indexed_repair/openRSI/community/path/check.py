"""Observer comparisons, exact short-path proofs and independent payment replay."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "495134294dc408039831acd5dc1e6b470c101f033f28abca81c29aed84e43da5"
T, P, A, B, C, X = range(6)  # X is the collector


def replay(row):
    """Independently regenerate every byte including both changed-budget controls."""
    ids = row["sites"] + [row["sink"]]
    doors = [[ids.index(v) for v in d] for d in row["doors"]]
    incoming = [[ids.index(v) for v in d if v != -1] for d in row["inlets"]]
    for i in range(5):
        peers = [v for v in range(5) if abs(v - i) == 1]
        assert sorted(incoming[i]) == sorted(v for v in doors[i] if v != X) == peers
        assert all(ids[v] % 2 != ids[i] % 2 for v in peers)
        assert row["addresses"][i][1] == ids[i] % 2
    left, right = row["funds"]
    surplus = [left, 0, 0, 0, right, 0]
    ready = row["first"][:]
    actual = [bytes.fromhex(w) for w in row["books"]]
    want = [bytearray() for _ in actual]
    lane = 0
    while sum(surplus[:X]):
        paid = [set() for _ in range(5)]
        for i in range(5):
            if ids[i] % 2 == lane:
                for _ in range(min(3, surplus[i])):
                    want[i].append(ready[i])
                    v = doors[i][ready[i]]
                    ready[i] = (ready[i] + 1) % 3
                    paid[i].add(v)
                    surplus[i] -= 1
                    surplus[v] += 1
        for i in range(5):
            if ids[i] % 2 != lane:
                for slot, j in enumerate(incoming[i]):
                    if i in paid[j]:
                        want[i].append(3 + slot)
        lane = 1 - lane
    assert actual == want and surplus[X] == left + right
    # Receipts stay distinct from the three numbered issues, including drains.
    return doors, [
        [b if b < 3 else 3 + incoming[i][b - 3] for b in w]
        for i, w in enumerate(actual)
    ]


def allowed(doors):
    return {
        s
        for s in product(range(3), repeat=3)
        if all(
            doors[j][s[j - A]] != j + 1 or doors[j + 1][s[j + 1 - A]] != j
            for j in (A, B)
        )
    }


def labels(doors, books):
    """Read completed trips by matching successive originals at their endpoints."""
    it = [iter(w) for w in books]
    last = [None] * 3
    entries = []
    for _ in range(books[A].count(3 + P)):
        before = tuple(last)
        i, j = P, A
        turns = []
        while j in (A, B, C):
            assert next(it[j]) == 3 + i
            d = next(it[j])
            assert d < 3
            turns.append((j, d))
            last[j - A] = d
            i, j = j, doors[j][d]
        entries.append((before, tuple(turns)))
    assert all(next(it[j], None) is None for j in (A, B, C))
    return entries


def trial(doors, s, j):
    s = list(s)
    trip = []
    while j >= 5 - len(s) and j < X:
        k = j + len(s) - 5
        d = (s[k] + 1) % 3
        s[k] = d
        trip.append((j, d))
        j = doors[j][d]
        assert len(trip) <= 2 * len(s) - 1
    return tuple(s), tuple(trip)


def decoder(doors):
    """Tabulate phases and ensuing B,C payments indexed by seven earlier replies."""
    phase = min({s[1:] for s in allowed(doors)})
    data = []
    for _ in range(8):
        after, trip = trial(doors, phase, B)
        i, d = trip[-1]
        data.append((phase, trip, int(doors[i][d] == A)))
        phase = after
    assert phase == data[0][0] and len({s for s, _, _ in data}) == 8
    bits = [r for _, _, r in data] * 2

    def keys(n):
        return [tuple(bits[8 + j - n : 8 + j]) for j in range(8)]

    assert len(set(keys(7))) == 8 and len(set(keys(6))) == 7
    assert len(set(zip(keys(6), bits[:8]))) == 8
    return dict(zip(keys(7), data, strict=True))


def verify_cycles():
    # Ordered doors at each reader. C has two separately numbered drains.
    for a, b, c in product(
        permutations([P, B, X]), permutations([A, C, X]), set(permutations([B, X, X]))
    ):
        doors = [None, None, a, b, c]
        decoder(doors)
        valid = allowed(doors)
        assert len(valid) == 21
        for s in product(range(3), repeat=3):
            for _ in range(6):
                s, _ = trial(doors, s, A)
            start = s
            seen = set()
            clocks = Counter()
            marks = []
            for _ in range(21):
                seen.add(s)
                s, trip = trial(doors, s, A)
                for i, d in trip:
                    clocks[i] += 1
                    if i == B and doors[i][d] == A:
                        marks.append(clocks[A] + 1)
            assert s == start and seen == valid
            assert clocks == {A: 24, B: 9, C: 3}
            assert gaps(marks + [marks[0] + 24]) == [6, 9, 9]


def gaps(marks):
    return sorted(v - u for u, v in zip(marks, marks[1:]))


def observe(row):
    doors, books = replay(row)
    credits = [b - 3 for b in books[A] if b >= 3]
    n = credits.count(P)
    replies = [t for t, i in enumerate(credits, 1) if i == B]
    left, right = row["funds"]
    if right:
        assert min(gaps(replies)) < 6
        return "second source", min(gaps(replies))
    records = labels(doors, books)
    if left == 120:
        assert n < 21
        return "short", n
    assert n >= 70
    indices = [t for t, i in enumerate(credits) if i == P]
    answer = decoder(doors)
    sent = doors[A].index(B)
    past = []
    forecasts = Counter()
    for k in range(6, 69):
        # Decide from A alone whether to ask B. The prior replies are closed
        # by the arrival from P, before any part of the next reply is read.
        if books[A][2 * indices[k] + 1] != sent:
            continue
        if k >= 27:
            phase, trip, ret = answer[tuple(past[-7:])]
            before, full = records[k]
            assert phase == before[1:] and trip == tuple(x for x in full if x[0] != A)
            forecasts["asks"] += 1
            forecasts["C"] += sum(j == C for j, _ in trip)
            forecasts["returns"] += ret
        diff = indices[k + 1] - indices[k] - 1
        assert diff in (0, 1)
        if k >= 27:
            assert diff == ret
        past.append(diff)
    assert forecasts == {"asks": 16, "C": 6, "returns": 6}
    for k in (27, 48):
        tour = records[k : k + 21]
        assert {s for s, _ in tour} == allowed(doors)
        assert records[k][0] == records[k + 21][0]
        assert Counter(i for _, trip in tour for i, d in trip) == {A: 24, B: 9, C: 3}
        marks = [v for v in replies if indices[k] < v <= indices[k + 21]]
        assert indices[k + 21] - indices[k] == 24 and gaps(marks + [marks[0] + 24]) == [
            6,
            9,
            9,
        ]
        # Boundary capacities, then total credits on the A-to-B group.
        first = Counter(s[0] for s, _ in tour)
        pair = Counter(s[:2] for s, _ in tour)
        assert sorted(first.values()) == [5, 8, 8] and first[sent] == 5
        cross = doors[B].index(C)
        assert sorted(pair.values()) == [2] * 3 + [3] * 5
        assert sum(n for (_, d), n in pair.items() if d == cross) == 6
        assert Counter(i for s, w in tour if s[0] == sent for i, d in w) == {A: 5}
    return "release", n


def main():
    if not __debug__:
        raise SystemExit("Assertions required")
    verify_cycles()
    data = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    counts = Counter(observe(row) for row in rows)
    assert Counter(k for k, v in counts.elements()) == {
        k: 12 for k in ("release", "short", "second source")
    }
    print("P entries or minimum B gap with two sources:", sorted(counts.items()))
    print("24 complete tours, 192 responses predicted including 72 C doors")


if __name__ == "__main__":
    main()
