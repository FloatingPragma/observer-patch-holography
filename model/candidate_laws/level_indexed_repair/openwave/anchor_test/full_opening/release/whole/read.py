"""Whole-word test of a single dated intervention at worker 35."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
BASE = R["BASE"]
BIDS = (3, 6, 7, 10, 14, 16, 19, 20, 23, 29, 30, 34)
W = 35


def cases():
    for n in (96, 102):
        for bid in range(38):
            yield n, bid, 0, 0
        for bid, tick, dose in product(BIDS, (30, 36), (1, 2, 3)):
            yield n, bid, tick, dose


DIGEST = "3115c9e662b5b9c972d7f1b0573d2242a24d8556df18144d919641e4170964ae"


def grouped(book, j):
    """Did another receipt share the intake? Require its closing issue."""
    count = 0
    for incoming, group in groupby(enumerate(book), lambda x: x[1] >= 251):
        if incoming:
            entries = list(group)
            count += len(entries)
            if count >= j:
                assert book[entries[-1][0] + 1] < 251
                return int(len(entries) > 1)
    raise AssertionError("Missing receipt")


def prior(books, doors, slots, flip):
    """Take just the predecessor closure of W's tenth receipt since release."""
    words = [bytes.fromhex(w) for w in books]
    stop = [i for i, op in enumerate(words[W]) if op >= 251][9] + 1
    todo = [(W, stop)]
    pos, sent = Counter(), Counter()
    while todo:
        v, end = todo.pop()
        while pos[v] < end:
            op = words[v][pos[v]]
            pos[v] += 1
            if op >= 251:
                u = slots[v][op - 251]
                j = words[u].index(248 + doors[u].index(v), sent[u, v]) + 1
                sent[u, v] = j
                todo.append((u, j))

    def payer(v, k):
        return [slots[v][op - 251] for op in words[v][: pos[v]] if op >= 251][k - 1]

    x, y = (grouped(words[v][: pos[v]], k) for v, k in ((12, 2), (17, 8)))
    assert x == (payer(28, 5) == 15)
    if not flip:
        assert y == (payer(29, 4) == 34)
    return x, y, payer(29, 4)


def companions(books, slots, v, ordinal):
    for incoming, group in groupby(bytes.fromhex(books[v]), lambda x: x >= 251):
        if incoming:
            batch = [slots[v][x - 251] for x in group]
            if W in batch:
                ordinal -= 1
                if ordinal == 0:
                    return tuple(u for u in batch if u != W)
    raise AssertionError("Missing transfer")


def audit():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    dictionary, rows = json.loads(raw)
    assert [r[:5] for r in rows] == [
        [f, *job] for f in (False, True) for job in cases()
    ]
    doors, order, hand, _ = BASE["opening"]()
    free, groups, clocks, counts = {}, {}, {}, Counter()
    for flip, n, bid, tick, dose, cut, before, after in rows:
        slots = [line[::-1] for line in order] if flip else order
        prep, books = ([dictionary[j] for j in page] for page in (before, after))
        start, runs, _ = BASE["run"](doors, slots, hand, (25, bid))
        assert R["pages"](runs) == prep
        _, measured, position, _ = R["service"](
            start, runs[-1][0], doors, slots, (n, n), tick, dose
        )
        assert measured == books and position == cut
        stamp = flip, n, bid
        if not dose:
            free[stamp] = prep[W], books[W]
            if bid not in BIDS:
                continue
            assert not prep[W]
            names, sizes = R["decode"](books, slots, W)
            assert names == (28, 22) * (n // 2) and sizes == (1,) * n
            test = (
                R["decode"](books, slots, 2)[1][5],
                companions(books, slots, 22, 12),
                companions(books, slots, 28, 11),
            )
            assert clocks.setdefault(bid, test) == test
            continue
        assert not prep[W] and books[W][: 2 * cut] == free[stamp][1][: 2 * cut]
        word = bytes.fromhex(books[W])
        assert sum(x >= 251 for x in word[:cut]) == tick
        assert word[cut - 1] >= 251 and word[cut] < 251
        x, y, fourth = prior(books, doors, slots, flip)
        if flip and bid == 3:
            assert fourth == 14 and y == 1
        assert groups.setdefault(bid, (x, y)) == (x, y)
        expected = (x, y if dose == 3 else 0)
        observed = tuple(grouped(word, k) for k in (tick + 1, tick + 5))
        assert observed == expected
        payers = R["decode"](books, slots, W)[0]
        pair = payers[tick], payers[tick + 4]
        assert pair == tuple(22 if bit and not flip else 28 for bit in expected)
        if dose == 3:
            expected_word = {
                (0, 1): "baaba",
                (0, 0): "baabb",
                (1, 1): "abbaa",
                (1, 0): "abbab",
            }
            assert "".join({22: "a", 28: "b"}[v] for v in payers[tick : tick + 5]) == (
                "babab" if flip else expected_word[x, y]
            )
        counts[dose, observed] += 1

    for flip, n in product((False, True), (96, 102)):
        assert (
            tuple(b for b in range(38) if free[flip, n, b] == free[flip, n, 3]) == BIDS
        )
    assert clocks[3] == (3, (), ()) and clocks[14] == (2, (), (15,))
    assert clocks[16] == (1, (13,), (15,))
    assert clocks[23] == (3, (), (15,)) and clocks[29] == (2, (13,), (15,))
    assert clocks[3] == clocks[7] == clocks[10]
    assert {bid for bid in BIDS if groups[bid] == (0, 1)} == {3, 6, 23}
    assert {bid for bid in BIDS if groups[bid] == (0, 0)} == {10}
    assert {bid for bid in BIDS if groups[bid] == (1, 0)} == {16, 19, 29, 30, 34}
    assert Counter(groups.values()) == {(0, 0): 1, (0, 1): 3, (1, 0): 5, (1, 1): 3}
    print("Bid, early report, group at 2, companions at 22 and 28")
    for bid in BIDS:
        print(bid, groups[bid], *clocks[bid])
    print("Cases by dose and two W answers", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    audit()
