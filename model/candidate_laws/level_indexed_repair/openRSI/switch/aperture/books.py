"""Check the full service and use each last issue to predict terminal readings."""

from collections import Counter
from gzip import open as compressed
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGESTS = {
    "short1.gz": "98569ba64e596c0a187c53b6ee1d25eea35d2e8d41c2c4d904f1840c139ccfe6",
    "tour1.gz": "c099e4a274d89a1c5aa7f33f98937abd8e6d11431ff61afb637ee8b72881af46",
    "short2.gz": "6de16723a341d73e3be7cfa416dc26adfcd9a731209b03a667015402b0c3fb70",
    "tour2.gz": "6b2c62426586d619689bfb002bfcef417ce4c01241917b141dfcd3df24be1354",
}
SIZE = (309894, 302496)
SKIP = 8192
PARENTS = ((0, 3, 4, 5, 2, 7, 7, 9, 10, 11), (0, 3, 3, 5, 2, 7, 8, 9, 9, 11))


def load(which, short=False):
    name = ("short" if short else "tour") + str(which + 1) + ".gz"
    with compressed(HERE / name, "rb") as f:
        head = f.readline()
        row = json.loads(head)
        digest = sha256(head)
        words = []
        for n in row["lengths"]:
            data = f.read(n)
            assert len(data) == n
            digest.update(data)
            words.append(data)
        assert not f.read(1) and digest.hexdigest() == DIGESTS[name]
    ids = row["sites"]
    base = 3 if short else 4
    assert len(ids) == len(words) == 13 + base
    assert ids[: base + 3] == ([6, 19, 8] if short else [1, 6, 19, 8]) + [3, 0, 5]
    assert ids[base + 3] == 10 and ids[base + 7] == 14
    assert row["funds"] == (60000 if short else 17200000)
    doors = [[ids.index(v) if v != 76 else -1 for v in ds] for ds in row["doors"]]
    slots = [
        {ids.index(v): j + 3 for j, v in enumerate(ds) if v != -1}
        for ds in row["inlets"]
    ]
    edges = {(i, i + 1) for i in range(base + 2)}
    edges.update((base + p, base + i) for i, p in enumerate(PARENTS[which], 3))
    for i, u in enumerate(ids):
        peers = {j for e in edges if i in e for j in e if i != j}
        assert (
            sorted(x for x in doors[i] if x >= 0) == sorted(peers) == sorted(slots[i])
        )
        assert all((ids[j] - u) % 2 for j in peers)
        assert row["addresses"][i][1] == u % 2
    return ids, doors, slots, row["funds"], row["first"], words


def block(initial, reply):
    """Saturated source and three-stage feeder, after an issue to A or from rest."""
    doors = ((None, None, 1), (0, None, 2), (1, None, 3), (2, None, 4))
    incoming = ({1: 3}, {0: 3, 2: 4}, {1: 3, 3: 4}, {4: 3, 2: 4})
    hand = list(initial)
    words = [bytearray() for _ in hand]
    surplus = [0] * 4
    for step in range(1, 51):
        paid = set()
        for i in range((step - 1) % 2, 4, 2):
            for _ in range(3 if i == 0 else surplus[i]):
                j = hand[i]
                words[i].append(j)
                hand[i] = (j + 1) % 3
                paid.add((i, doors[i][j]))
            surplus[i] = 0
        if step == reply:
            paid.add((4, 3))
        for i in range(step % 2, 4, 2):
            for j, c in incoming[i].items():
                if (j, i) in paid:
                    words[i].append(c)
                    surplus[i] += 1
        if (3, 4) in paid:
            assert not any(surplus[1:]) and hand == [1, 1, 0, 0]
            receipts = words[0].count(3)
            cost = len(words[0]) - 2 * receipts
            if step != 34:
                assert (step, receipts, cost) == ((26, 5, 34) if reply else (42, 8, 55))
            return step, receipts, cost, tuple(map(bytes, words))
    raise AssertionError("Missing launch")


def service(data, indices, hands, stock, lane):
    """Full short control or final partial feeder run. Match every remaining byte."""
    ids, doors, slots, _, _, words = data
    base = len(ids) - 13
    overlap = []
    launches = 0
    while sum(stock):
        old = sum(stock[base:])
        paid = set()
        for i, u in enumerate(ids):
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[i])):
                j = hands[i]
                assert words[i][indices[i]] == j
                indices[i] += 1
                hands[i] = (j + 1) % 3
                stock[i] -= 1
                paid.add((i, doors[i][j]))
        if (base - 1, base) in paid:
            launches += 1
            if old:
                overlap.append(launches)
        for i, u in enumerate(ids):
            if u % 2 == lane:
                continue
            for j, c in slots[i].items():
                if (j, i) in paid:
                    assert words[i][indices[i]] == c
                    indices[i] += 1
                    stock[i] += 1
        lane = 1 - lane
    assert indices == list(map(len, words))
    return launches, overlap


def tour(which):
    data = load(which)
    ids, doors, slots, remaining, hand, words = data
    assert hand[:4] == [1, 0, 2, 0]
    assert doors[:4] == [[-1, -1, 1], [0, -1, 2], [1, -1, 3], [2, -1, 4]]
    assert slots[:4] == [{1: 3}, {0: 3, 2: 4}, {1: 3, 3: 4}, {4: 3, 2: 4}]
    blocks = {d: block([1, 1, 0, 0], d) for d in (0, *range(1, 26, 2))}
    assert {d: v[0] for d, v in blocks.items()} == {d: 26 if d else 42 for d in blocks}
    opening = block(hand[:4], 0)
    assert opening[0] == 34
    idx = [0] * len(ids)
    exposed = spent = 0

    def trace(part):
        nonlocal remaining
        _, ticks, cost, book = part
        assert remaining >= 63
        for i, chunk in enumerate(book):
            assert words[i].startswith(chunk, idx[i])
            idx[i] += len(chunk)
        remaining -= cost
        assert words[4][idx[4]] == slots[4][3]
        idx[4] += 1
        return ticks, cost

    trace(opening)
    hand[:4] = [1, 1, 0, 0]
    last = bytearray([255] * 13)
    seen = set()
    end = SKIP + SIZE[which]
    counts = Counter()
    replies = returns = total = 0
    while remaining >= 63:
        if total == SKIP:
            assert 255 not in last
            first = bytes(last)
        if total == end:
            assert bytes(last) == first and len(seen) == SIZE[which]
        inside = SKIP <= total < end
        if inside:
            seen.add(bytes(last))
            counts[tuple(last[:3])] += 1
        i = 4
        steps = 0
        while i >= 4:
            j = words[i][idx[i]]
            assert j == hand[i]
            hand[i] = (j + 1) % 3
            last[i - 4] = j
            idx[i] += 1
            dest = doors[i][j]
            steps += 1
            if inside and (i, dest) == (5, 4):
                replies += 1
            if dest >= 4:
                assert words[dest][idx[dest]] == slots[dest][i]
                idx[dest] += 1
            i = dest
        assert steps <= 25 and i in (-1, 3)
        ticks, cost = trace(blocks[steps if i == 3 else 0])
        if inside:
            returns += int(i == 3)
            spent += cost
            exposed += ticks
        total += 1
    assert total > end
    stock = [0] * len(ids)
    stock[0] = remaining
    stock[4] = 1
    extra, bad = service(data, idx, hand, stock, 1)
    assert not bad
    print(
        "layout",
        which + 1,
        "entrances",
        total + 1 + extra,
        "distinct",
        len(seen),
        "T receipts",
        exposed,
        "cost",
        spent,
        "B replies",
        replies,
        "A returns",
        returns,
        flush=True,
    )
    return counts, doors[4:7], replies, returns, exposed, spent


def short_control(which):
    data = load(which, True)
    ids, _, _, funds, hand, _ = data
    n, bad = service(data, [0] * len(ids), hand, [funds] + [0] * (len(ids) - 1), 0)
    print(
        "short",
        which + 1,
        n,
        "entrances",
        "overlaps",
        len(bad),
        "first",
        bad[:3],
        flush=True,
    )
    return n, bad


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for i in (0, 1):
        short_control(i)
        tour(i)
