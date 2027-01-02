"""Rebuild the ordinary openings and measure the two job prices with no guide edits."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
BASE = HERE.parents[2] / "free_persistence"
FIRST = run_path(str(BASE / "opening.py"))
RUN = run_path(str(HERE.parent / "read.py"))["run"]
DOORS, SLOTS, *_ = run_path(str(HERE.parent / "read.py"))["opening"]()
SITES = range(38)
assert all(38 not in row or row.count(38) == 1 for row in DOORS)


def replay(hand, slots, grants, lane=0, labels=None):
    """Check all signed bytes including the order of simultaneous receipts."""
    hand = hand.copy()
    stock = [4 if labels is not None else 1] * 38
    masks = labels.copy() if labels is not None else [31] * 38
    for u in grants:
        stock[u] += 1
    expected = [bytearray() for _ in SITES]
    while max(stock) > 1:
        paid = {}
        for u in range(lane, 38, 2):
            for _ in range(min(3, stock[u] - 1)):
                d = hand[u]
                v = DOORS[u][d]
                expected[u].append(8 * masks[u] + d)
                hand[u] = (d + 1) % 3
                stock[u] -= 1
                paid[u, v] = masks[u]
        for v in range(1 - lane, 38, 2):
            for j, u in enumerate(slots[v]):
                if (u, v) in paid:
                    expected[v].append(8 * paid[u, v] + 3 + j)
                    masks[v] |= paid[u, v]
                    stock[v] += 1
        lane = 1 - lane
    assert stock == [1] * 38 and masks == [31] * 38
    return hand, lane, {str(v): z.hex() for v, z in enumerate(expected) if z}


def trace(hand, slots, lane, program, parts):
    for grants, books in zip(program, parts, strict=True):
        if len(grants) == 1:
            hand, words, _ = RUN(DOORS, slots, hand, grants)
            lane, expected = words[0]
        else:
            hand, lane, expected = replay(hand, slots, grants, lane)
        assert books == expected
    return hand


def initial(seed, flip, raw):
    stream = FIRST["draws"](seed)
    hand = [FIRST["below"](stream, 3) for _ in SITES]
    labels = [0] * 38
    for i, h in enumerate(FIRST["sources"]()):
        labels[2 * h] = 1 << i
    slots = [sorted(row, reverse=bool(flip)) for row in SLOTS]
    end, lane, words = replay(hand, slots, (), labels=labels)
    assert words == raw
    return slots, end, lane


def winning(books, pair, slots):
    for u in pair:
        debit = next((x for x in bytes.fromhex(books.get(str(u), "")) if x < 251), None)
        if debit is None:
            return False
        v = DOORS[u][debit - 248]
        if v == 38:
            return False
        assert 251 + slots[v].index(u) in bytes.fromhex(books[str(v)])
    return True


def summarize(slots, hand, lane, pair, records):
    a, b = pair
    data = dict(zip(sorted(set(LAB["programs"](a, b))), records, strict=True))
    for program, parts in data.items():
        trace(hand, slots, lane, program, parts)

    def get(p, stop):
        return data[tuple((u,) for u in p) + stop]

    for u in pair:
        assert get((), ((u,),)) == [{str(u): bytes([248 + hand[u]]).hex()}]

    def hit(p, stop):
        parts = get(p, stop)[-len(stop) :]
        books = {k: "".join(r.get(k, "") for r in parts) for k in set().union(*parts)}
        return winning(books, pair, slots)

    def once(p):
        return {u for u in SITES if hit(p, ((u,),))}

    for test in (((a, b),), ((a,), (b,))):
        assert not hit((), test)
        assert all(not hit((u,), test) for u in pair)
        assert hit((a, b), test) and hit((b, a), test)
    assert all(not hit((u,), ((a, b),)) for u in SITES)
    assert not any(once(p) for p in ((), (a,), (b,)))
    good = once((a, b))
    assert good == once((b, a))
    aa = once((a, a))
    bb = once((b, b))
    return len(good), len(good - aa - bb), len(aa), len(bb), len(good - set(pair))


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "1f32a134cbab56b08a31f6814c42668f664b4c7ea60397ad3d3b2e3d5a5d446f"
    )
    counts = Counter()
    rows = {}
    for (f, seed, books, tests), expected in zip(
        json.loads(raw), product(range(2), range(128)), strict=True
    ):
        assert (f, seed) == expected
        slots, hand, lane = initial(seed, f, books)
        counts[f, len(tests)] += 1
        for (a, b, records), ab in zip(tests, LAB["pairs"](DOORS, hand), strict=True):
            assert ab == (a, b)
            result = summarize(slots, hand, lane, ab, records)
            assert rows.setdefault((seed, ab), result) == result
    for f in (0, 1):
        assert [counts[f, k] for k in range(3)] == [120, 7, 1]
    assert [r[0] for r in rows.values()] == [27, 31, 31, 1, 15, 32, 13, 26, 26]
    assert list(map(sum, zip(*rows.values()))) == [202, 196, 0, 8, 198]
    print("8/128 openings qualify. All 9 pairs pass both two-probe checks.")
    print(
        "202 of 342 single launches deliver both working tickets. 196 also reject AA and BB."
    )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
