"""A first-bid comparison with all signed probe books kept."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "read.py"))
F, X = W["F"], W["X"]
RAW = "6eff07a64dc166b5ed25224ea5bad6cac15eff7a8140fcfb7dd74404373609a1"


def verify(row, slots, h, turn, start, bid):
    prep, setup, loaded, pages, reports, paid, bids, lane, sample = row
    assert (prep, paid) == (start, bid)
    counts = Counter()

    def include(book):
        for v, word in book.items():
            for code in bytes.fromhex(word):
                counts[(int(v), code)] += 1

    def singles(h, turn, grants, books):
        for u, book in zip(grants, books, strict=True):
            h, turn, calculated = X["replay"](h, slots, [u], turn)
            assert book == calculated
            include(book)
        return h, turn

    h, turn = singles(h, turn, prep, setup)
    end, turn = F["replay"](h, slots, turn, 240, 240, loaded, pages)
    assert h == end
    include(pages)
    q = W["rate"](pages, slots, reports)
    h, turn = singles(end, turn, bid, bids)
    assert turn == lane
    snapshot = counts.copy()
    singles(h, turn, [26, 13, 16], sample)
    return q, h, turn, snapshot, sample


def control(slots, pair, controls, h, lanes):
    """Same pulse windows. The first sign at 11 distinguishes the joint start."""
    assert len(controls) == 6 and lanes == (0, 1)
    a, b = pair
    assert a[3]["11"][600:840] == b[3]["11"][600:840]
    assert a[3]["18"][480:672] == b[3]["18"][480:672]
    assert a[4][47:70] == b[4][47:70]
    for row in pair:
        sent, got = F["measuring"](row[3], slots, row[4])
        assert sent == [(326 + 30 * i, 54 + 5 * i) for i in range(4)]
        assert got == [(127 + 12 * i, 54 + 5 * i) for i in range(4)]
    for i, batches in enumerate(([[11, 18]], [[11], [18]], [[18], [11]])):
        left, right = controls[2 * i : 2 * i + 2]
        for turn, sample in zip(lanes, (left, right), strict=True):
            state = h
            for grants, page in zip(batches, sample, strict=True):
                state, turn, book = X["replay"](state, slots, grants, turn)
                assert book == page
        if i:
            assert left == right
        else:

            def totals(book):
                return {v: Counter(bytes.fromhex(page)) for v, page in book.items()}

            assert totals(left[0]) == totals(right[0])
            assert bytes.fromhex(left[0]["11"])[0] == 251 + slots[11].index(18)
            assert bytes.fromhex(right[0]["11"])[0] == 250
            assert F["D"][11][2] == 0
    print("11 receives from 18 or pays 0, separate grants erase contrast")


def check():
    raw = decompress((HERE / "paths.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RAW
    panels = json.loads(raw)
    assert len(panels) == 2
    for flip, (priority, cold, panel, controls) in enumerate(panels):
        assert flip == priority and len(panel) == 76
        slots, h0, first = X["initial"](1744, flip, cold)
        twins = Counter()
        shifts = []
        for u in range(38):
            pair = panel[2 * u : 2 * u + 2]
            twin = ([18], [36]) if u == 18 else ([36, u], [])
            q, h, lane, counts, sample = verify(pair[0], slots, h0, first, [36], [u])
            r, g, other, total, copy = verify(pair[1], slots, h0, first, *twin)
            assert q == 1 and (r == 0 if u == 18 else r in (0, 1))
            assert h == g and counts == total and sample == copy
            if u != 18:
                twins[r] += 1
            if lane != other:
                shifts.append(u)
                for k in range(38):
                    assert X["replay"](h, slots, [k], lane) == X["replay"](
                        g, slots, [k], other
                    )
            if u == 33:
                control(slots, pair, controls, h, (lane, other))
        assert twins == {0: 13, 1: 24}
        assert shifts == [0, 5, 16, 19, 30, 33, 35, 37]
        print(
            "Priority",
            priority,
            "early rates",
            twins,
            "quiet swap at 18, lane changes",
            shifts,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
