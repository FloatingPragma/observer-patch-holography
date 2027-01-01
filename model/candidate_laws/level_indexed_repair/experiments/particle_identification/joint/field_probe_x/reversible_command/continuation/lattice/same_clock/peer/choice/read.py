"""Check the two-reader choice by ordinary service and compare exterior books."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BITS = tuple(product((0, 1), repeat=2))
CASES = (("mutual", 0), ("mutual", 1), ("mutual", 2), ("away", 2))


def replay(row, mode, x, y, choice):
    """Predict the six active books from their physical contacts and opening."""
    group = row["group"]
    u, v, *outside = group
    pair = [u, v]
    assert u % 2 == 0 and v % 2 == 1 and len(set(group)) == 6
    graph = {int(k): value for k, value in row["chart"].items()}
    assert set(graph) == set(group)
    hands = {i: 0 for i in group}
    for j, i in enumerate(pair):
        side = graph[i][0]
        face = side.index(pair[1 - j])
        assert [side[(face + k) % 3] for k in (1, 2)] == outside[2 * j : 2 * j + 2]
        hands[i] = (face + int(mode == "away")) % 3
    loads = Counter({u: (3, 1, 2)[choice], v: (1, 3, 2)[choice]})
    masks = Counter({u: 3 + 4 * x, v: 5 + 2 * y})
    starts = {i: [loads[i], hands[i], masks[i]] for i in group}
    marks = {i: [0, 0] for i in group}
    words = {i: bytearray() for i in group}
    pages = {i: [] for i in group}
    direct, first, front = [0] * 6, [0] * 4, [[], []]
    # Four occupied or vacant exterior registers receive at most once each.
    for turn in range(5):
        h = pair[turn % 2]
        count = max(0, loads[h] - 1)
        assert count <= 2
        for _ in range(count):
            d = hands[h]
            recipient = graph[h][0][d]
            slot = graph[recipient][1].index(h)
            payload = masks[h]
            words[h].append(8 * payload + d)
            words[recipient].append(8 * payload + 3 + slot)
            loads[h] -= 1
            loads[recipient] += 1
            hands[h] = (d + 1) % 3
            assert not pages[h]
            old = masks[recipient]
            joined = old | payload
            if joined != old and joined.bit_count() == 2:
                assert recipient in outside
                pages[recipient].append([(3, 5).index(joined), recipient, 1])
            masks[recipient] = joined
            values = [
                max(a, b) for a, b in zip(marks[recipient], marks[h], strict=True)
            ]
            if recipient in pair:
                j = pair.index(recipient)
                assert not front[j]
                values[j] = 1
                front[j].append(values[1 - j])
                first[j] = starts[h][1] + 1
                first[2 + j] = first[1 - j]
                direct[1 - j] = len(front[1 - j])
                direct[2 + j] = direct[4 + j] = direct[j]
            marks[recipient] = values
    assert max(loads.values()) == 1 and sum(loads.values()) == 4
    books = {
        str(i): dict(
            opening=starts[i],
            word=words[i].hex(),
            final=[loads[i], hands[i], masks[i]],
            known=marks[i],
            pages=pages[i],
        )
        for i in group
    }
    return dict(books=books, direct=direct, first=first, front=front)


def read(row, case, side):
    """The addressed buyer uses the payload of its first receipt."""
    target = row["group"][2 + 2 * side]
    (byte,) = bytes.fromhex(case["books"][str(target)]["word"])
    assert byte % 8 >= 3 and byte // 8 in ((3, 7), (5, 7))[side]
    return int(byte // 8 == 7)


def audit(row):
    assert len(row["runs"]) == 16
    counts = []
    for mode, choice in CASES:
        views = []
        for x, y in BITS:
            case = row["runs"][f"{mode}/{x}{y}/{choice}"]
            assert case == replay(row, mode, x, y, choice)
            books = case["books"]
            group = row["group"]
            external = [books[str(i)] for i in group[2:]]
            views.append(external)
            # Check what the joined owners could learn from version zero.
            assert [int(books[str(i)]["opening"][2] == 7) for i in group[:2]] == [x, y]
            if mode == "away":
                assert [read(row, case, k) for k in (0, 1)] == [x, y]
            elif choice == 2:
                assert [read(row, case, k) for k in (0, 1)] == [1, 1]
            else:
                assert read(row, case, choice) == (x, y)[choice]
        counts.append(len({json.dumps(v, sort_keys=True) for v in views}))
    assert counts == [2, 2, 1, 4]
    return counts


def check():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "f863e79915273914ffe6c23b2d7a0b04246f5d11d9b50343468683685af72f31"
    )
    data = json.loads(raw)
    assert set(data) == {"4/1", "5/1", "6/-1"}
    # Other labels can have arrived before the first crossing in either direction.
    for x, y in BITS:
        for a, b in product(range(32), repeat=2):
            assert ((3 + 4 * x) | a) | ((5 + 2 * y) | b) == 7 | a | b
    return {label: audit(row) for label, row in data.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Distinct exterior books for U, V, split, outward split", check())
