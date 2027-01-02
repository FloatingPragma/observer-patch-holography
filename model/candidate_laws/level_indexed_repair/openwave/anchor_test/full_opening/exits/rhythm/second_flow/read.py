from pathlib import Path
from runpy import run_path
from gzip import decompress
from hashlib import sha256
from fractions import Fraction as F
from itertools import product
import json

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE.parents[1] / "read.py"))
D = X["DOORS"]
V = range(38)
TABLE = {
    (0, 7): (7, 5, 4, 3),
    (1, 7): (637, 506, 385, 294),
    (2, 7): (637, 557, 406, 315),
    (3, 7): (637, 608, 427, 336),
    (1, 2): (182, 181, 125, 99),
    (4, 7): (357, 357, 246, 195),
    (0, 0): (357, 357, 246, 195),
}
N = 2520
EXTRA = (3, 5, 11)


def archive():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "b2af019c127db207b797aac0d891297652df3f26a28b18c3cfffdcf891945202"
    )
    return json.loads(raw)


def coefficients():
    # Each entry is the number paid per directed door, in units of T/91.
    a = (
        [91, 91]
        + [65, 65, 65, 65, 52, 52, 52, 52, 65, 65]
        + [52] * 8
        + [39] * 12
        + [26] * 6
    )
    b = (
        [0, 0, 14, 51, 14, 51, 31, 21, 31, 21, 14, 51]
        + [31, 21] * 4
        + [18, 21] * 6
        + [14, 12] * 3
    )
    for v in V:
        assert set(D[v]) - {38} == {u for u in V if v in D[u]}
        if v >= 2:
            assert 3 * a[v] == sum(a[u] for u in D[v] if u < 38)
            assert 3 * b[v] == sum(b[u] for u in D[v] if u < 38) + 91 * (v in EXTRA)
    reachable = {0, 1, 38}
    for _ in V:
        reachable.update(v for v in V if reachable.intersection(D[v]))
    assert len(reachable) == 39
    return a, b


def replay(slots, hand, lane, k, m, pages):
    t, *_ = TABLE[k, m]
    hand = hand.copy()
    cash = [0, 4000] + [0] * 36
    w = [bytearray() for _ in V]
    loaded = False
    r = n = 0
    while n < N:
        receipts = [[] for _ in V]
        for v in range(lane, 38, 2):
            if v == 1 or (loaded and v == 0):
                assert cash[v] >= 3
            if v in EXTRA and (not m or k == 4) and n >= 196:
                assert cash[v] >= 3
            for _ in range(min(3, cash[v])):
                cash[v] -= 1
                d = hand[v]
                hand[v] = (d + 1) % 3
                w[v].append(248 + d)
                u = D[v][d]
                if u < 38:
                    receipts[u].append(v)
        for u, payers in enumerate(receipts):
            if payers:
                cash[u] += len(payers)
                w[u].extend(251 + j for j, v in enumerate(slots[u]) if v in payers)
        r += len(receipts[0])
        if loaded and lane == 0:
            n += 1
            assert all(0 in receipts[v] for v in EXTRA)
            if m and n % m == 0:
                for v in EXTRA:
                    cash[v] += k
            if n in (196, 196 + t, 196 + 2 * t, 196 + 3 * t):
                quiet = [v for v in range(2, 38) if v not in EXTRA or (m and k != 4)]
                state = (tuple(hand), tuple(cash[v] for v in quiet))
                if n == 196:
                    before = state
                    last = [len(row) for row in w]
                    first = None
                else:
                    assert state == before
                    now = [row[i:] for row, i in zip(w, last, strict=True)]
                    if first is None:
                        first = now
                    assert now == first
                    last = [len(row) for row in w]
        if not loaded and r >= 2:
            assert lane == 1
            loaded = True
            cash[0] += 4000
            if not m:
                for v in EXTRA:
                    cash[v] += 4000
        lane ^= 1
    assert pages == {str(i): row.hex() for i, row in enumerate(w)}
    return first


def measure(pages, slots, k, m, pair):
    word = bytes.fromhex(pages["18"])
    tags = [251 + slots[18].index(v) for v in (11, 17, 31)]
    _, x, y, z = TABLE[k, m]
    positions = [i for i, c in enumerate(word) if c == tags[1]]
    cuts = [positions[199 + j * y] for j in range(4)]
    blocks = [word[i:j] for i, j in zip(cuts, cuts[1:])]
    assert len(set(blocks)) == 1
    block = blocks[0]
    assert len(block) == 2 * (x + y + z)
    assert [block.count(tag) for tag in tags] == [x, y, z]
    assert 7 * x + 16 * y == 33 * z
    if k == 4 or not m:
        count = sum(
            {a, b} == set(tags[1:])
            for a, b in zip(block, block[1:] + block[:1], strict=True)
        )
        assert (
            count
            == {(False, 4): 126, (False, 0): 127, (True, 4): 128, (True, 0): 123}[
                pair, k
            ]
        )


def blind(pages, slots, a, b):
    """From 18 alone forecast all directed counts, without the grant menu."""
    word = bytes.fromhex(pages["18"])[1200:7200]
    assert len(word) == 6000
    size = next(i for i in range(1, 3001) if word[i:] == word[:-i])
    y, z = (word[:size].count(251 + slots[18].index(v)) for v in (17, 31))
    U, W = F(y - z, 13), F(4 * z - 3 * y, 21)
    turns = [av * U + bv * W for av, bv in zip(a, b, strict=True)]
    assert all(n.denominator == 1 for n in turns)
    for v in V:
        length = int(3 * turns[v] + sum(turns[u] for u in slots[v]))
        page = bytes.fromhex(pages[str(v)])[1200 : 1200 + 2 * length]
        assert len(page) == 2 * length and page[:length] == page[length:]
        block = page[:length]
        assert all(block.count(i) == turns[v] for i in range(248, 251))
        assert all(block.count(251 + j) == turns[u] for j, u in enumerate(slots[v]))
    return turns


def check():
    a, b = coefficients()
    for flip, (priority, cold, rows) in zip((False, True), archive(), strict=True):
        assert priority == flip
        slots, h, start = X["initial"](1744, flip, cold)
        for (pair, (k, m)), (p, g, d, (setup, pages)) in zip(
            product((False, True), TABLE), rows, strict=True
        ):
            assert (p, g, d) == (pair, k, m)
            hand, lane = h, start
            for v, record in zip((34, 37) if pair else (), setup, strict=True):
                hand, lane, expected = X["replay"](hand, slots, [v], lane)
                assert record == expected
            turns = blind(pages, slots, a, b)
            measure(pages, slots, k, m, pair)
            phase = replay(slots, hand, lane, k, m, pages)
            s = F(26, 51) if not m else min(F(26, 51), F(k, m))
            t, *_ = TABLE[k, m]
            for v in V:
                amount = (a[v] + s * b[v]) * t / 91
                assert turns[v] == amount
                assert all(phase[v].count(i) == amount for i in range(248, 251))
        print("priority", flip, "verified", len(rows), "releases, all 38 books")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
