"""Standalone replay of the 1486 covariance comparison. Standard library only."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
from json import loads
from pathlib import Path

DIGEST = "a24d9db426e0a64ede51c8fdab3e5021a15215f926d459c218bf7d069a5ea532"
# Zero denotes collection. The two copies of it at a leaf are distinct doors.
DOORS = {
    19: (0, 0, 8),
    8: (19, 21, 3),
    21: (0, 38, 8),
    38: (23, 21, 0),
    23: (40, 10, 38),
    10: (23, 0, 3),
    3: (8, 10, 0),
    40: (0, 0, 23),
}
START = ((1, 0, 0, 2, 0, 2, 2, 2), (1, 0, 0, 2, 0, 1, 0, 2))
PLACEMENTS = ((26, 52), (), (25, 52))
BLOCK = (21, 38, 10, 3)
SLOTS = {
    (reverse, u): sorted((v for v in row if v), reverse=reverse)
    for reverse in (True, False)
    for u, row in DOORS.items()
}


def pay(hand, u, reverse=False):
    """One unit at clearance. Only the current holder can have surplus."""
    books = {i: bytearray() for i in DOORS}
    while u:
        k = hand[u]
        books[u].append(k)
        hand[u] = (k + 1) % 3
        v = DOORS[u][k]
        if v:
            books[v].append(3 + SLOTS[reverse, v].index(u))
        u = v
    return books


def leaf(word):
    return word.count(0) - word.count(1)


def replay():
    raw = decompress(Path(__file__).with_name("streams.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    streams = loads(raw)
    assert [k for k, *_ in streams] == [
        [r, 0, 0, c, 113, 118] for r in (False, True) for c in (0, 1)
    ]
    count = 0
    for (reverse, _, _, command, _, _), *records in streams:
        ends = []
        for placement, record in zip(PLACEMENTS, records, strict=True):
            hand = dict(zip(DOORS, START[command], strict=True))
            starts = set()
            blocks = []
            grants = Counter()
            for j in range(1, 53):
                for _ in range(5):
                    starts.add(tuple(hand.values()))
                    row = []
                    for u in BLOCK:
                        books = pay(hand, u, reverse)
                        grants[u] += 1
                        assert [w.hex() for w in books.values()] == record[
                            sum(grants.values()) - 1
                        ]
                        row.append((leaf(books[19]), leaf(books[40])))
                    blocks.append(row)
                u = 19 if j in placement else 40
                books = pay(hand, u, reverse)
                grants[u] += 1
                assert [w.hex() for w in books.values()] == record[
                    sum(grants.values()) - 1
                ]
            assert len(record) == sum(grants.values()) == 1092
            count += len(record)
            ends.append((hand, grants))
            totals = []
            for sign in (1, -1):
                rows = [[x + sign * y for x, y in row] for row in blocks]
                totals.append(sum(sum(row) ** 2 for row in rows))
                means = [sum(col) for col in zip(*rows, strict=True)]
                if placement == (26, 52):
                    assert not any(means)
                    for i, j in product(range(4), repeat=2):
                        assert sum(row[i] * row[j] for row in rows) == 52 * int(i == j)
            assert (len(starts), totals) == {
                (26, 52): (260, [208, 208]),
                (): (130, [208, 208]),
                (25, 52): (255, [206, 210]),
            }[placement]
            print(
                "reverse",
                reverse,
                "command",
                command,
                "pay 19",
                placement,
                "starts",
                len(starts),
                "squares",
                totals,
            )
        assert ends[0] == ends[2]
    print(count, "single admissions, all eight books exactly reproduced")


def cleared(h):
    # Previous outgoing links must form a forest rooted at collection.
    last = {u: DOORS[u][k - 1] for u, k in zip(DOORS, h, strict=True)}
    for i in DOORS:
        seen = set()
        while i:
            if i in seen:
                return False
            seen.add(i)
            i = last[i]
    return True


def five(h):
    hand = dict(zip(DOORS, h, strict=True))
    score = Counter()
    for _ in range(5):
        hits = []
        for i, u in enumerate(BLOCK):
            books = pay(hand, u)
            x, y = leaf(books[19]), leaf(books[40])
            assert abs(x) + abs(y) <= 1
            if x or y:
                hits.append((i, x + y, x - y))
        for i, p, q in hits:
            score[i] += p
            score[4 + i] += q
            score[8 + i] += 1
            for j, r, s in hits:
                if i < j:
                    score[12 + i * 4 + j] += p * r
                    score[28 + i * 4 + j] += q * s
    assert tuple(hand.values()) == h
    for i in range(4):
        score[8 + i] -= 1
    nxt = {}
    for u in (19, 40):
        step = hand.copy()
        pay(step, u)
        nxt[u] = tuple(step.values())
    return nxt, [(i, x) for i, x in score.items() if x]


def universal():
    # Direct paths, without the door coordinates used in the main proof.
    table = {h: five(h) for h in product(range(3), repeat=8) if cleared(h)}
    assert len(table) == 2080

    def accepts(h, placement):
        score = [0] * 44
        for j in range(1, 53):
            nxt, delta = table[h]
            for i, x in delta:
                score[i] += x
            h = nxt[19 if j in placement else 40]
        return not any(score)

    winners = [
        p for p in combinations(range(1, 53), 2) if all(accepts(h, p) for h in table)
    ]
    assert winners == [(26, 52)]
    assert not any(accepts(h, p) for h in table for p in PLACEMENTS[1:])
    print(
        "Only universal placement",
        winners[0],
        "among 1326, both controls fail at all 2080 starts",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    replay()
    universal()
