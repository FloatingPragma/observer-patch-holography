"""An echo priced from one retained page, checked by the other observer."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE / "radar_read.py"))


def price(page, shifted):
    """The entire caller input is a page value and the declared instrument."""
    author, credit = (page & 0xFFFFFFFF)-1, page >> 32
    present = bool(page) if shifted else author == 0 and 10 <= credit <= 12
    return 3 if present else 4


def call(pages, shifted):
    deadline, retained = pages[5]
    assert deadline == 18
    return price(retained[0], shifted)


def contact_words(row):
    return {u: bytes(x & 7 for x in bytes.fromhex(word)) for u, word in row["words"].items()}


def matched(books, count=6):
    for u, (out, inc) in books.items():
        for i in range(count):
            for v, bits in out[i]:
                if v in books:
                    assert dict(books[v][1][i])[u] == bits
            for v, bits in inc[i]:
                if v in books:
                    assert dict(books[v][0][i])[u] == bits


def constant(books, u, n):
    for rows in books[u]:
        assert all(len(r) == 3 and list(dict(r)) == list(dict(rows[0])) for r in rows[:n])


def measured(t, chart, row, left, right):
    w, d, e = 2*t+3, 2*t+1, 2*t+6
    read = RADAR["READ"]
    books = {h: read(chart, h, row["words"][str(h)], 7 if h in (w, 2*t+24) else 6)
             for h in chart}
    matched(books)
    for u in (0, t+1, 3*t, w, 2*t+24):
        constant(books, u, len(books[u][0]))
    # W --> 4 on 1,2. Then 4 --> 7 and 7 --> 0 on 2,3.
    constant(books, 7, 3)
    constant(books, 4, 2)
    assert list(dict(books[4][0][2])) == list(dict(books[4][0][1]))
    assert dict(books[w][1][6])[2*t+24] == dict(books[2*t+24][0][6])[w]
    for u, mid, front, cut in ((29, 4, 7, left), (2*t+5, e, d, right)):
        assert (u not in dict(books[mid][1][2])) == bool(cut)
        assert (mid not in dict(books[front][1][3])) == bool(cut)
        assert front in dict(books[0][1][3])

    f, g = row["marks"]
    a, _ = RADAR["groups"](books[0][1], f)
    b, _ = RADAR["groups"](books[w][1], g)
    assert a == [0, 3, 6, 6 if left and right else 9, 12, 15]
    assert b == [0, 0, 3, 6, 9, 12, 15]
    # At 0, test the W credit directly. Independently price the round trips.
    local = next(i for i, seen in enumerate(a, 1) if seen >= 9)-1
    assert local == RADAR["returns"](a, g, 3)-1
    assert local == RADAR["returns"](b, f, 9)-3
    return local, books


def compare(data, shifted, original=None):
    hits, prices, readings = Counter(), Counter(), Counter()
    seeds = (1477, 613) if shifted else (1477,)
    assert len(data) == 6*len(seeds)
    for seed, level, priority in product(seeds, (2, 3, 4), (0, 1)):
        t = 2*4**level
        w = 2*t+3
        key = f"{level}/{priority}"
        d = data[f"{seed}/{key}" if shifted else key]
        chart = {int(k): v for k, v in d["chart"].items()}
        assert len(chart) == 25 and len(d["rows"]) == 8
        for u, (near, order) in chart.items():
            assert tuple(near) == RADAR["EXTENT"]["contacts"](level, u)
            assert order == sorted(near, reverse=bool(priority))
        if level == 4:
            sites = RADAR["EXTENT"]["collar"](chart, size=733)
            assert {1120, 1138, 1544, 1122} <= sites
            assert sites.isdisjoint({38, 46, 56})
        ordinary, controls = set(), set()
        for left, right in product((0, 1), repeat=2):
            stem = f"{left}/{right}/"
            row, control = (d["rows"][stem + bit] for bit in ("1", "0"))
            # Commit W's call before using any part of 0's record.
            predicted = call(row["pages"], shifted)
            cost, books = measured(t, chart, row, left, right)
            assert cost == measured(t, chart, control, left, right)[0]
            assert cost == 3 + left*right
            hits[seed, predicted == cost] += 1
            prices[cost] += 1
            assert row["marks"] == control["marks"]
            assert row["events"] == control["events"]
            assert contact_words(row) == contact_words(control)
            if shifted:
                assert row["traffic"] == control["traffic"]
                if seed == 1477:
                    earlier = original[key]["rows"][stem + "1"]
                    assert row["marks"] == earlier["marks"]
                    assert contact_words(row) == contact_words(earlier)
                    assert row["events"] == earlier["events"]
            for sample in (row, control):
                assert [credit for credit, _ in sample["pages"]] == list(range(3, 22, 3))
                assert not any(pg[0] for _, pg in sample["pages"][:5])

            def report(sample):
                # Stop at credit 18, before W replies.
                return sample["words"][str(w)][:66], tuple(sample["marks"][1][:18])

            ordinary.add(report(row))
            controls.add((report(control), str(control["pages"][:6])))
            assert control["pages"][5][1][0] == ((16+priority) << 32) + w+1
            page = row["pages"][5][1][0]
            author, credit = (page & 0xFFFFFFFF)-1, page >> 32
            readings[author, credit] += 1
            # 0 actually hears X through each working route and Y through V.
            assert dict(books[0][1][3]) == {7: 1-left, t+1: 2, 2*t+1: 1-right}
            if shifted:
                assert dict(books[7][1][4])[2] == 1-left
                if cost == 4:
                    assert not page
                elif priority:
                    assert (author, credit) == (0, 11+right)
                else:
                    assert (author, credit) == (7, 13-left)
        assert len(ordinary) == len(controls) == 1
    print("Remote calls", dict(hits), "return counts", dict(prices), "pages", dict(readings))
    return hits, prices


def main():
    original = RADAR["load"]("seal.json.gz",
                             "a12a8dcd67b97537267965726072fcf8283565b0fe08b350b44084080efa05d5")
    shifted = RADAR["load"]("shift_seal.json.gz",
                            "a4c855a784638c7f5dc837d88cced2dbdc6a69c8f2a95d4b96ebc0b47dcdc826")
    assert compare(original, False) == ({(1477, True): 15, (1477, False): 9}, {3: 18, 4: 6})
    assert compare(shifted, True, original) == ({(1477, True): 24, (613, True): 24}, {3: 36, 4: 12})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
