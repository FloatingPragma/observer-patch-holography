"""Replay every issue and received date on two eight-register placements."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
RECORD = HERE / "books.json.gz"
SHA256 = "627c5ac41e946a59e5fdc409397e44bc6b274ee74e7bdedb5f98fbcd52fb7ff9"
LEVELS = {2: [0, 33, 96, 38, 129, 103, 35, 37], 202: [0, 3, 8, 10, 19, 21, 23, 25]}


def replay(ch, row):
    """Use local books for available credit and for the next door, with no C calls."""
    ids = ch["ids"]
    names = ids + [ch["sink"]]
    send = [[names.index(j) for j in line] for line in ch["near"]]
    take = [[ids.index(j) for j in line if j >= 0] for line in ch["priority"]]
    for i, neighbors in enumerate(send):
        parents = [j for j in neighbors if j != 8]
        assert take[i] == sorted(
            parents, key=ids.__getitem__, reverse=ch["reversed_priority"]
        )
        assert all(i in send[j] and ids[i] % 2 != ids[j] % 2 for j in parents)
    x, y, funding = row["x"], row["y"], row["funding"]
    paired = row["setting"] == "pair"
    left = [0, 4] if x else [4, 0]
    right = [3, 5] if y else [5, 3]
    surplus = [1, funding, 5, 6, *left, *right]
    assert row["stock"] == [v + 1 for v in surplus]
    routes = [
        [1, 8, 8],
        [0, 2, 3],
        [4, 5, 1],
        [6, 7, 1] if paired else [7, 1, 6],
        [2, 8, 8],
        [2, 8, 8],
        [3, 8, 8],
        [3, 8, 8],
    ]
    for i, hand in enumerate(row["hand"]):
        assert 0 <= hand < 3 and send[i][hand:] + send[i][:hand] == routes[i]
    books = [bytearray() for _ in ids]
    front = [[], []]
    first, direct = [0] * 4, [0] * 6
    collected = 0
    replies = []
    for turn in range(100):
        if collected == sum(surplus):
            break
        lane = turn % 2
        inbox = [set() for _ in ids]
        count_h = sum(letter < 3 for letter in books[1])
        for i, book in enumerate(books):
            if ids[i] % 2 != lane:
                continue
            issued = sum(letter < 3 for letter in book)
            balance = surplus[i] + len(book) - 2 * issued
            assert balance >= 0
            for k in range(issued, issued + min(balance, 3)):
                book.append((row["hand"][i] + k) % 3)
                j = routes[i][k % 3]
                if j == 8:
                    collected += 1
                else:
                    inbox[j].add(i)
        if lane == 0 and count_h == 21:
            replies.append(inbox[1].copy())
        for i, paid in enumerate(inbox):
            for j in sorted(paid, key=take[i].index):
                books[i].append(3 + take[i].index(j))
                if i > 1:
                    continue
                # Only the direct edge can bring a newer P or H date on this tree.
                if j == 1 - i:
                    direct[j] = len(front[j])
                    direct[2 + i] = direct[4 + i] = direct[i]
                    first[i] = 1 + row["hand"][j]
                    first[2 + i] = first[j]
                front[i].append(direct[1 - i])
    assert collected == sum(surplus)
    assert all(
        surplus[i] + len(b) == 2 * sum(t < 3 for t in b) for i, b in enumerate(books)
    )
    assert row["words"] == [b.hex() for b in books]
    assert row["front"] == front and row["direct"] == direct and row["first"] == first
    if funding == 7:
        immediate = ({2} if x == 0 else set()) | ({3} if not paired or y else set())
        assert replies == ([immediate] if immediate else [set(), {2, 3}])


def check(ch):
    assert ch["ids"] == LEVELS[ch["level"]]
    records = {}
    prefixes = set()
    for r in ch["trials"]:
        replay(ch, r)
        setting, x, y, funding = (r[k] for k in ("setting", "x", "y", "funding"))
        p, h = (bytes.fromhex(b) for b in r["words"][:2])
        assert p == bytes([0, 3, 1, 3, 2, 3] * 2 + [0, 3, 1, 3, 2])
        dates, other = r["front"]
        assert dates[:-1] == [3, 5, 7, 10, 11, 13, 14]
        assert r["direct"] == [6, dates[-1], 6, 13, 6, 13]
        assert r["first"] == [3, 1, 1, 3]
        if funding == 7:
            prefixes.add((h[:35], tuple(other[:14])))
            assert h[32:35] == bytes((2, 0, 1)) and h[:35].count(2) == 7
            # H first reports date 14 on its seventh issue to P. The next such
            # issue is immediately after the next one or two branch receipts.
            end = h.index(2, 35)
            incoming = h[35:end]
            assert len(incoming) in (1, 2) and all(e >= 3 for e in incoming)
            assert sum(e >= 3 for e in h[:35]) == 14
            assert dates[-1] == 14 + len(incoming)
        else:
            assert dates[-1] == 16
        records[setting, x, y, funding] = r
    assert len(prefixes) == 1
    assert len(ch["trials"]) == 16 and set(records) == set(
        product(("single", "pair"), (0, 1), (0, 1), (7, 6))
    )
    results = []
    for x, y in product((0, 1), repeat=2):
        a, b = (records[s, x, y, 7] for s in ("single", "pair"))
        flipped = records["single", x, 1 - y, 7]
        assert a["words"][:2] == flipped["words"][:2]
        assert all(a[k] == flipped[k] for k in ("front", "first", "direct"))
        # A larger club that pools the branch books can already see the swaps.
        for trial in (a, b):
            for role, xx, yy, first in ((2, 1 - x, y, 11), (3, x, 1 - y, 17)):
                other = records[trial["setting"], xx, yy, 7]
                t, u = (bytes.fromhex(r["words"][role]) for r in (trial, other))
                index = next(i for i, (m, n) in enumerate(zip(t, u), 1) if m != n)
                assert index == first - ch["reversed_priority"]
        observed = (a["front"][0][-1], b["front"][0][-1])
        assert observed == (16 - x, 15 + (x ^ y))
        results.append(observed)
    assert set(results) == set(product((15, 16), repeat=2))
    print(ch["level"], "reverse" if ch["reversed_priority"] else "default", results)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit("Keep assertions. Use --native to rerun service.")
    if sys.argv[1:]:
        trials = run_path(str(HERE / "acquire.py"))["acquire"]()
        raw = json.dumps(trials, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"]:
            with RECORD.open("xb") as f:
                f.write(compress(raw, mtime=0))
            print(sha256(raw).hexdigest())
        assert raw == decompress(RECORD.read_bytes())
    raw = decompress(RECORD.read_bytes())
    assert sha256(raw).hexdigest() == SHA256
    charts = json.loads(raw)
    assert len(charts) == 4 and {
        (c["level"], c["reversed_priority"]) for c in charts
    } == set(product((2, 202), (False, True)))
    for chart in charts:
        check(chart)


if __name__ == "__main__":
    main()
