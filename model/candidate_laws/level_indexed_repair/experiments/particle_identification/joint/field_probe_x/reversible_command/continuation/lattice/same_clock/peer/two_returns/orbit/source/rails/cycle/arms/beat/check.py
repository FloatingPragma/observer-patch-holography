"""Verify native contacts, predict H's two streams from P, and test the windows."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
buyer = run_path(str(HERE.parent / "check.py"))["buyer"]
HASH = "6c18fff26d91ff3996b89a5b1dd84739a4d34e706574eac7c0853a19cf7feb63"
M = (8, 2, 4, 6, 0, 6, 4, 2)


def replay(row):
    """Use only each opening and the ordinary two-lane service."""
    ids = row["ids"] + [row["sink"]]
    assert len(set(ids)) == 12 and ids[0] == 0
    send = [[ids.index(h) for h in ports] for ports in row["near"]]
    take = [[ids.index(h) for h in peers if h >= 0] for peers in row["priority"]]
    hand = row["hand"][:]
    parent = (1, 0, 0, 2, 0, 4, 1, 6, 1, 8, 7)
    for i, j in enumerate(parent):
        assert row["names"][i][1] == ids[i] % 2
        assert send[i][hand[i]] == j
        peers = {j} | {k for k, v in enumerate(parent) if v == i}
        assert sorted(take[i]) == sorted(h for h in send[i] if h < 11) == sorted(peers)
        assert all(ids[h] % 2 != ids[i] % 2 for h in peers)
    for i in (2, 4, 6, 8, 7):
        side = row["extension"] if i == 7 else row["side"]
        assert send[i][(hand[i] + side) % 3] == (10 if i == 7 else i + 1)
    assert row["stock"] == [1025, 1025] + [1] * 9
    surplus = [1024, 1024] + [0] * 10
    tape = [bytearray() for _ in send]
    credit = [0] * 11
    known = [[0, 0] for _ in send]
    front = [[], []]
    lane = 0
    while surplus[-1] < 2048:
        paid = set()
        for u in range(11):
            if ids[u] % 2 != lane:
                continue
            for _ in range(min(3, surplus[u])):
                d = hand[u]
                v = send[u][d]
                paid.add((u, v))
                hand[u] = (d + 1) % 3
                tape[u].append(d)
                surplus[u] -= 1
                surplus[v] += 1
        for v in range(11):
            for r, u in enumerate(take[v]):
                if (u, v) in paid:
                    tape[v].append(3 + r)
                    credit[v] += 1
                    for k in (0, 1):
                        known[v][k] = max(known[v][k], known[u][k])
                    if v < 2:
                        known[v][v] = credit[v]
                        front[v].append(known[v][1 - v])
        lane = 1 - lane
    assert not any(surplus[:-1])
    assert [t.hex() for t in tape] == row["words"] and front == row["front"]


def repeat(word, n):
    return (word * (1 + n // len(word)))[:n]


def branch(side, extension):
    """One purchase each group. The middle and buyer act in the same lane."""
    near = middle = leaf = carry = due = 0
    result = []
    boundary = []
    for _ in range(2 * 21):
        jobs = [(near + i) % 3 for i in range(1 + carry)]
        result.append(int(0 in jobs))
        near = (near + len(jobs)) % 3
        back = due and leaf == 0
        leaf = (leaf + due) % 3
        jobs = [(middle + i) % 3 for i in range((side in jobs) + back)]
        middle = (middle + len(jobs)) % 3
        carry = int(0 in jobs)
        due = int(extension in jobs)
        boundary.append((near, middle, leaf, carry, due))
    period, count = (21, 8) if extension else (8, 3)
    assert boundary[0] == boundary[period]
    assert result == repeat(result[:period], len(result))
    assert sum(result[:period]) == count
    return tuple(result[:period])


def split(sums):
    """P sees consecutive increments only. Do not use phase, doors or H's book."""
    for ones in combinations(range(8), 3):
        d = tuple(int(i in ones) for i in range(8))
        c = tuple(s - d[i % 8] for i, s in enumerate(sums))
        if set(c) <= {0, 1} and c[21:] == c[: len(c) - 21]:
            yield c[:21], d


def forecast(p, c, d):
    """Every possible origin. Reserve the following complete tour at H."""
    short = {}
    for i in range(168):
        prefix = p[i : i + 27]
        ((left, right),) = split(prefix)
        assert (repeat(left, 195)[27:], repeat(right, 195)[27:]) == (
            c[i + 27 : i + 195],
            d[i + 27 : i + 195],
        )
        short.setdefault(prefix[:-1], set()).add(prefix[-1])
    assert len(short) == 167 and sum(len(v) > 1 for v in short.values()) == 1


def sample(p, c, d, start, stride):
    left, right = [], []
    for j in range(start - 1, start - 1 + 8 * stride, stride):
        a, b = sum(c[j : j + 4]), sum(d[j : j + 4])
        assert a in (1, 2) and b in (1, 2)
        assert (a == b) == (sum(p[j : j + 4]) != 3)
        left.append(a - 1)
        right.append(b - 1)
    return sum(left), sum(right), sum(x == y for x, y in zip(left, right, strict=True))


def verify(row):
    replay(row)
    side = row["side"]
    slow = branch(side, row["extension"])
    fast = branch(side, None)
    dates, _ = buyer(row, row, 0, 570)
    _, (c, d) = buyer(row, row, 1, 570)
    p = tuple(dates[j + 1] - dates[j] - 1 for j in range(1, 571))
    assert p == tuple(a + b for a, b in zip(c, d, strict=True))
    assert c == repeat(slow, 570) and d == repeat(fast, 570)
    forecast(p, c, d)
    if (row["level"], side, row["extension"]) == (2, 1, 1):
        assert "".join(map(str, p[:27])) == "202002011020020110200201102"
        assert "".join(map(str, c[27:35])) == "01001001"
        assert "".join(map(str, d[27:35])) == "00100101"
        assert p[44:70] == p[85:111] and (c[70], c[111]) == (1, 0)
    census = Counter((sum(c[j : j + 4]) - 1, sum(d[j : j + 4]) - 1) for j in range(168))
    assert census == {(0, 0): 40, (0, 1): 40, (1, 0): 44, (1, 1): 44}
    # The two instruments match counts on selected dates, not on the full tour.
    for k in range(25):
        assert sample(p, c, d, 16 + 21 * k, 1) == (4, 4, M[(3 + 3 * k) % 8])
    for k in range(9):
        assert sample(p, c, d, 3 - side + 63 * k, 5) == (4, 4, M[(3 + k) % 8])
        assert sample(p, c, d, 16 + 63 * k, 5)[:2] == (3, 4)
    return len({p[j : j + 27] for j in range(168)})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress((HERE / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == HASH
    rows = json.loads(raw)
    assert [
        (r["level"], r["side"], r["extension"], r["reverse_priority"]) for r in rows
    ] == list(product((2, 202), (1, 2), (1, 2), (False, True)))
    for row in rows:
        assert verify(row) == 168
    print(
        len(rows),
        "free releases, 168 origins each, two streams over the next 168 groups",
    )
