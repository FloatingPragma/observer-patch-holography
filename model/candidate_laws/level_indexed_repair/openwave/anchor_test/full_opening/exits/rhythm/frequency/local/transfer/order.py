"""Observer 13 compares signed entries. Only the archived prompt payments are needed."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path


def contact(row):
    # Worker 14 occupies the middle receiving slot at 13 under both priorities.
    return [i for i, x in enumerate(row, 1) if x == 252]


def compare(books, flip, j):
    shift = 24 * j
    start = 490 + shift
    gate = (302 + 15 * j,)
    n, a, b, ab = (books[p, ()] for p in ((), (34,), (37,), (34, 37)))
    bid, aid, both, pair = (books[p, gate] for p in ((), (34,), (37,), (34, 37)))
    assert n == a and len(n) == len(b) == 669
    assert len(bid) == len(both) == 667 and len(aid) == 668
    assert both == b[: len(both)]
    assert bid[: start - 1] == n[: start - 1]
    assert bid[start - 1 :] == b[start - 1 : len(bid)]
    assert aid[start - 1 :] == ab[start - 1 : len(aid)]
    assert next(i for i, (x, y) in enumerate(zip(bid, b), 1) if x != y) == 24 - int(
        flip
    )
    assert next(
        i for i, (x, y) in enumerate(zip(bid, aid), 1) if x != y
    ) == start + 9 + int(flip)
    for pos in range(start, 670):
        assert (n[pos - 1] != b[pos - 1]) == ((pos - start) % 24 < 10)
    for i in range(start - 1, 669 - 9, 24):
        assert Counter(n[i : i + 10]) == Counter(b[i : i + 10])
    # Check the incoming sign on single entries and the full turn's contact counts.
    for row, early, combined in (
        (n, False, False),
        (a, False, False),
        (b, True, False),
        (ab, True, True),
        (bid, True, False),
        (aid, True, True),
        (both, True, False),
        (pair, True, True),
    ):
        turn = row[start - 1 : start + 23]
        assert Counter(turn) == Counter(n[start - 1 : start + 23])
        assert (turn[1] >= 251) == early and (turn[10] >= 251) == combined
        arrival = contact(row)[80 + 4 * j]
        assert arrival == start + (0 if early else 4 - int(flip))
        assert sum(x < 251 for x in row[:arrival]) == 244 + 12 * j + 2 * (not early)


def main():
    raw = decompress(Path(__file__).with_name("prompt.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "dec58f17df4ea3330adb217d0ee44d9a1072334369e129a0c10f1edbce299571"
    )
    panels = json.loads(raw)
    assert [p[0] for p in panels] == [False, True]
    for flip, _, cases in panels:
        for load in (350, 368, 374):
            books = {}
            for zero, prep, bids, (setup, pages, _, paid) in cases:
                if zero != load or bids not in ([], [302], [347]):
                    continue
                assert all("13" not in page for page in setup)
                assert [entry[0] for entry in paid] == bids
                row = bytes.fromhex(pages["13"])
                assert set(row) == set(range(248, 254))
                # Each receipt from 14 matches a door-zero issue of 14.
                assert len(contact(row)) == bytes.fromhex(pages["14"]).count(248)
                books[tuple(prep), tuple(bids)] = row
            assert len(books) == 12
            for j in (0, 3):
                compare(books, flip, j)
            print("Verified at", load, 675 - load, "reversed priority", flip)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
