"""Autonomous memory needed for 33's marked and cyclic turn reports."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from math import lcm
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "history.py"))
C = H["C"]


def decode(peers, raw):
    book = bytes.fromhex(raw[1][C["SITES"].index(33)])
    h = 0
    out = bytearray()
    while h < len(book):
        turn = 0
        for j, arm in enumerate(C["ARMS"]):
            assert book[h] == j
            h += 1
            if h < len(book) and book[h] >= 3:
                assert peers[33][book[h] - 3] == arm
                turn |= 1 << j
                h += 1
        out.append(turn)
    return bytes(out)


def evidence():
    data = decompress((HERE / "history.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "174b5ed2c80cacf0f58bfc68aaf19bd2993120f4a2431a8881e84ed83f161e6b"
    )
    priorities = []
    for (books, peers, first, _), rows in zip(
        C["SRC"]["captures"](), json.loads(data), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        panels = []
        for name, p, row in zip(H["NAMES"], H["PERIODS"], rows, strict=True):
            words = C["read"](name, p, start, peers, row, H["policy"])
            log = decode(peers, row)
            assert len(log) == 704
            for j, w in enumerate(words):
                assert all((u >> j) & 1 == w[t % len(w)] for t, u in enumerate(log))
            panels.append((log, words))
        priorities.append(panels)
    assert len(priorities) == 2 and priorities[0] == priorities[1]
    return priorities[0]


def leaves(logs):
    tails = sorted({w[i:] for w in logs for i in range(len(w))})
    # A proper extension, if present, comes immediately after a prefix in this order.
    tips = [
        w
        for i, w in enumerate(tails)
        if i + 1 == len(tails) or not tails[i + 1].startswith(w)
    ]

    def state(x):
        i = bisect_left(tips, x)
        assert tips[i].startswith(x)
        return i

    step = [state(w[1:]) for w in tips]
    for w in logs:
        i = state(w)
        for x in w:
            assert tips[i][0] == x
            i = step[i]
    return len(tails), tips


def marked(x, y):
    for w in (x, y):
        assert len(leaves([w])[1]) == 698
    n, tips = leaves([x, y])
    assert n == 1397 and len(tips) == 1391
    truncated = [w[:76] for w in tips]
    assert all(not v.startswith(u) for u, v in zip(truncated, truncated[1:]))
    assert x[612:] in tips and y[612:] in tips
    assert x[612:687] == y[612:687] and x[687] ^ y[687] == 4
    print(
        "Recorded turns", len(x), len(y), "different suffixes", n, "leaves", len(tips)
    )


def distinct(words, mod, k):
    return len({(i % mod, (w + w)[i : i + k]) for w in words for i in range(len(w))})


def cycles(a, b):
    assert len(a) == 123 and len(b) == 703
    assert distinct([a], 1, 47) < 123 == distinct([a], 1, 48)
    assert distinct([b], 1, 60) < 703 == distinct([b], 1, 61)
    eligible = [
        (i, j)
        for i, j in combinations(range(1, 72), 2)
        if len({((i + 1) // 2) % 3, ((j + 1) // 2) % 3, 0}) == 3
    ]
    words = {H["predicted"](i, j) for i, j in eligible}
    assert len(eligible) == 576 and len(words) == 144
    assert {len(w) for w in words} == {81}
    p = lcm(123, 703, 81)
    assert p == 2334663 == 41 * 703 * 81

    def length(w):
        return next(k for k in range(61, 82) if distinct([w], 3, k) == 81)

    lengths = Counter(map(length, words))
    assert lengths == {61: 138, 62: 3, 66: 3}
    assert length(H["predicted"](1, 3)) == 66
    assert length(H["predicted"](26, 70)) == 61
    assert all(length(H["predicted"](1, i)) == 61 for i in (33, 39))
    counts = [41 * 703 * distinct(words, 3, k) for k in (75, 76)]
    assert counts == [325728723, 336191472] and counts[1] == p * len(words)
    # One credit per return. Every schedule shares two consecutive silent turns.
    receipts = sum(a) * (p // 123) + sum(b) * (p // 703) + 39 * (p // 81)
    assert receipts == 3127794 and receipts % 703 != 0
    assert lcm(receipts, 703) == receipts * 703
    for w in words:
        assert sum(w) == 39 and bytes(3) not in w + w
        for t in (3238, 3239, 3240):
            total = sum(
                sum(z) * (t // len(z)) + sum(z[: t % len(z)]) for z in (a, b, w)
            )
            assert total == 4340
    print("Same receipt credit 4340 at three cuts for", len(words), "words")
    print("Per word", p, "minimum identifying lengths", lengths)
    print("Pooled distinct windows of 75 and 76 turns", counts)


def check():
    (x, (a, b, c)), (y, (a2, b2, c2)) = evidence()
    assert a == a2 and b == b2
    assert (c, c2) == (H["predicted"](1, 33), H["predicted"](1, 39))
    marked(x, y)
    cycles(a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
