"""A grant, two deliveries and the independent clocks of 14 and 26."""

from pathlib import Path
from runpy import run_path
import json
from hashlib import sha256
from gzip import decompress
from bisect import bisect_right, bisect_left
from collections import Counter

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "prompt.py"))
X, L = Q["X"], Q["L"]
raw = decompress((HERE / "books.json.gz").read_bytes())
assert (
    sha256(raw).hexdigest()
    == "df7a4de995561a0622e4f83cfabc176992c27801c6f515d71c91259fc538b35b"
)


def pulses(r):
    return [
        d
        for i, (d, c) in enumerate(r)
        if i >= 2
        and (
            c - r[i - 1][1] == 5
            or (r[i - 1][1] - r[i - 2][1], c - r[i - 1][1]) == (4, 3)
        )
        and d > 240
    ]


def compare(b):
    for j in range(200):
        try:
            at = b.got[13][14][80 + 4 * j]
            date = bisect_right(b.ticks[13], at) - 12 * j
            lo, hi = [
                bisect_right(b.ticks[0], b.got[0][11][r + 5 * j]) for r in (103, 104)
            ]
            yield j, date, hi - lo
        except IndexError:
            return


def compare_clocks(book, r, bid, flip):
    early = {0: [], 302: [247, 260], 308: [247, 259], 310: [259], 317: [259]}[bid]
    common = list(range(272, 1689, 12))
    hits = pulses(r)
    assert hits == (early + common + [1699, 1709] if bid else [])
    signs = "".join("+" if x >= 251 else str(x - 248) for x in book.rows[11])
    marked = [
        i
        for i in range(600, len(signs) + 1)
        if signs[i - 7 : i] in ("++12+++", "+20+++1")
    ]
    if not bid:
        assert not marked
        return
    assert marked == (
        ([625] if bid == 302 else [])
        + [655]
        + list(range(685, 4226, 30))
        + [4255, 4279]
    )
    for j in marked:
        i = bisect_left(book.sent[11][18], j)
        assert r[i][0] in hits
    # A local pulse at 247 on the 308 copy has no corresponding sender mark.
    assert [r[bisect_left(book.sent[11][18], j)][0] for j in marked] == hits[
        int(bid == 308) :
    ]
    for i, issue in enumerate(common + [1699]):
        m = 685 + 30 * i
        k = 113 + 5 * i
        assert bisect_left(book.sent[11][18], m) == k and r[k][0] == issue
        send = book.bracket(11, m)
        receive = book.bracket(18, book.got[18][11][k])
        y = 90 + 4 * i
        assert book.bounds(send, 14, book.sent[14][13]) == (y, y)
        assert book.bounds(receive, 14, book.sent[14][13]) == (y, y + 1)
        z = 68 + 3 * i
        for pair in (send, receive):
            assert book.bounds(pair, 26, book.sent[26][17]) == (z, z + int(i == 119))
        if i < 119:
            # Entire flight enclosed by these two local postings at 26.
            assert book.sent[26][17][z - 1] == 406 + 18 * i
            assert send[0][26] >= 406 + 18 * i
            assert receive[1][26] == 411 + int(flip) + 18 * i
            assert book.sent[26][17][z] == 413 + 18 * i


def check(flip, cold, cases):
    slots, h, lane = X["initial"](1744, flip, cold)
    before = None
    for (bids, row), bid in zip(cases, (0, 302, 308, 310, 317), strict=True):
        assert bids == ([bid] if bid else [])
        assert (
            Q["replay"](h, slots, lane, 864, [], bids, total=1728, finish=True) == row
        )
        _, pages, r, admission, late = row
        assert [a for a, b in admission] == bids
        book = L["Books"](slots, pages)
        totals = [
            Counter(bytes.fromhex(pages[k] + late.get(k, "")))
            for k in map(str, range(38))
        ]
        if before is None:
            before = totals
        assert totals == before
        assert len(book.got[13][14]) == 576
        assert len(book.got[0][11]) == 720 + int(bool(bid))
        train = list(compare(book))
        if bid:
            first = {302: (244, 3), 308: (246, 3), 310: (246, 3), 317: (246, 6)}[bid]
            expected = [first] + [(244, 3)] * 121 + [(242, 5), (242, 3)]
        else:
            expected = [(246, 6)] * 121 + [(245, 6), (242, 3), (242, 4)]
        assert [(j, *x) for j, x in enumerate(expected)] == train
        compare_clocks(book, r, bid, flip)
        print(flip, bid, len(train), "joint comparisons,", len(pulses(r)), "pulses")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for row, flip in zip(json.loads(raw), (False, True), strict=True):
        assert row[0] == flip
        check(*row)
