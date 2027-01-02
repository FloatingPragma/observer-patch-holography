"""Single releases. Only Python's standard library and the observer books."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
BIDS = (21, 22, 32)
BLOCKS = {
    (162, 0): (7, 117, 78, 5670),
    (0, 162): (7, 126, 84, 5670),
    (6, 6): (16, 9, 6, 420),
}


def cases():
    for bid in BIDS:
        for block, (n, *_) in BLOCKS.items():
            for k in (n, n + 1):
                pair = tuple(k * x for x in block)
                yield bid, pair, 0, 0
                if block == (6, 6):
                    for tick in (30, 36):
                        for extra in (1, 2):
                            yield bid, pair, tick, extra


DIGEST = "8b581b8cd6d468f63a8826ec2a3a1a5a1f7eebec728537dbf96ba757381ad216"


def raw_book():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    a, b = json.loads(raw)
    for panel in (a, b):
        assert [row[0] for row in panel] == json.loads(json.dumps(list(cases())))
        assert all(isinstance(r, list) for _, r in panel)
    return a, b


def decode(books, slots, u):
    """Just one receiver's book, with its own issues closing intake groups."""
    payers = []
    groups = []
    for incoming, batch in groupby(bytes.fromhex(books[u]), lambda x: x >= 251):
        if incoming:
            events = list(batch)
            payers.extend(slots[u][op - 251] for op in events)
            groups.extend([len(events)] * len(events))
    return tuple(payers), tuple(groups)


def period(word):
    return next(i for i in range(1, len(word) + 1) if word[i:] + word[:i] == word)


def read_period(pages, slots, u, d, skip):
    names, sizes = decode(pages, slots, u)
    result = []
    for w in (names, sizes, tuple(zip(names, sizes, strict=True))):
        block = w[skip * d : (skip + 1) * d]
        assert len(block) == d and w[skip * d : (skip + 4) * d] == 4 * block
        result.append(period(block))
    return tuple(result)


def inspect(panel, flip, slots):
    reports = {(i, tuple(f), k, a): value for (i, f, k, a), value in panel}
    misses = []
    for bid in BIDS:
        for block, (n, c, w, h) in BLOCKS.items():
            mixed = min(block) != 0
            for k in (n, n + 1):
                pair = tuple(k * g for g in block)
                _, pages, _, _ = reports[bid, pair, 0, 0]
                skip = 5 if mixed else 2
                assert read_period(pages, slots, 22, c, skip)[0] == c
                test = read_period(pages, slots, 35, w, skip)
                if not mixed:
                    if test[0] != w:
                        misses.append((bid, pair))
                    assert test == (2 if flip and bid == 32 else w, w, w)
                else:
                    assert (
                        test
                        == {
                            21: (2 if flip else 6, 6, 6),
                            22: (6, 1, 6),
                            32: (2, 1, 2),
                        }[bid]
                    )
                assert len(decode(pages, slots, 22)[0]) == c * k
                assert len(decode(pages, slots, 35)[0]) == w * k
                assert (
                    sum(x < 251 for page in pages for x in bytes.fromhex(page)) == k * h
                )
    assert len(misses) == 4 * flip
    print("Reversed priority" if flip else "Ordinary priority", "W misses", misses)
    return reports


def intervention(reports, flip, slots):
    for n in (96, 102):
        pair = (n, n)
        for bid in BIDS:
            _, pages, _, _ = reports[bid, pair, 0, 0]
            w, sizes = decode(pages, slots, 35)
            a, b = 22, 28
            slow, fast = (b, a, a, b, a, b), (b, a) * 3
            expected = fast if bid == 32 or (bid == 21 and flip) else slow
            assert w[30:54] == expected * 4
            for j in range(30, 54, 6):
                assert sizes[j : j + 6].count(2) == (4 if bid == 21 else 0)
            for tick in (30, 36):
                for dose in (1, 2):
                    _, after, cut, _ = reports[bid, pair, tick, dose]
                    assert after[35][: 2 * cut] == pages[35][: 2 * cut]
                    t = bytes.fromhex(after[35])
                    assert sum(op >= 251 for op in t[:cut]) == tick
                    assert t[cut - 1] >= 251 and t[cut] < 251
                    arm = decode(after, slots, 35)[0]
                    if bid in (21, 22) and not flip:
                        expected_third = b if dose == 1 and bid == 21 else a
                        assert arm[tick : tick + 3] == (a, b, expected_third)
                    if bid == 32 and not flip:
                        assert arm[tick : tick + 3] == (b, a, b)


def service(hand0, lane, doors, slots, pair, tick, extra, cuts=()):
    """One copy of the three-issue rule. Visit counts are only for proof cuts."""
    hand = hand0.copy()
    purse = [0] * 38
    purse[:2] = pair
    tape = [bytearray() for _ in purse]
    credit = 0
    pulse = None
    snapshots = []
    quiet = 0
    for step in range(10000):
        if step in cuts:
            snapshots.append((hand.copy(), purse.copy(), list(map(len, tape))))
        if extra and pulse is None and credit >= tick:
            assert credit == tick
            purse[35] += extra
            pulse = len(tape[35])
        incoming = [[] for _ in purse]
        idle = True
        for u in range(lane, 38, 2):
            if cuts and step < cuts[1] and u < 2 and pair[u]:
                assert purse[u] >= 3
            for _ in range(min(3, purse[u])):
                idle = False
                tape[u].append(248 + hand[u])
                v = doors[u][hand[u]]
                purse[u] -= 1
                hand[u] = (hand[u] + 1) % 3
                if v != 38:
                    incoming[v].append(slots[v].index(u))
        for v, row in enumerate(incoming):
            if row:
                tape[v].extend(251 + d for d in sorted(row))
                purse[v] += len(row)
        credit += len(incoming[35])
        quiet = quiet + 1 if idle else 0
        lane = 1 - lane
        if quiet == 2:
            assert not any(purse) and bool(extra) == (pulse is not None)
            return hand, [b.hex() for b in tape], pulse, snapshots
    raise AssertionError("did not clear")


def pages(records):
    return ["".join(w.get(str(u), "") for _, w in records) for u in range(38)]


def pump(snapshots, block, words, longer, c, w, h, doors):
    """Certify an insertion that can be repeated for any representable multiplier."""
    first, second, third = snapshots
    v = list(block) + [0] * 36
    assert first[0] == second[0] == third[0]
    for x, y in ((first, second), (second, third)):
        assert [a - b for a, b in zip(x[1], y[1], strict=True)] == v
    added = 0
    received = Counter()
    loss = Counter()
    size = 0
    for u, raw in enumerate(words):
        a, b, z = (snapshot[2][u] for snapshot in snapshots)
        whole = bytes.fromhex(raw)
        piece = whole[a:b]
        assert piece == whole[b:z]
        assert whole[:a] + piece + whole[a:] == bytes.fromhex(longer[u])
        paid = [op - 248 for op in piece if op < 251]
        size += len(paid)
        received[u] = len(piece) - len(paid)
        assert len(paid) - received[u] == v[u]
        if v[u]:
            # Every visit pays all three. Extra stock leaves the whole prefix
            # and each replayed block unchanged at every other site.
            assert len(paid) == 3 * (7 if min(block) else 140)
            added += len(paid) - received[u]
        loss[u] = sum(doors[u][side] == 38 for side in paid)
        if u == 22:
            assert period(tuple(op for op in piece if op >= 251)) == c
    assert (received[22], received[35], size) == (c, w, h)
    assert loss.total() == added == sum(block)
    assert sum(loss[u] for u in range(32, 38)) == loss.total()


def physical(reports, doors, slots, hand, prior):
    for (bid, pair, tick, extra), (opening, actual, pulse, tail) in reports.items():
        start, before, _ = BASE["run"](doors, slots, hand, (25, bid))
        assert pages(before) == opening
        lane = before[-1][0]
        end, expected, pos, _ = service(start, lane, doors, slots, pair, tick, extra)
        assert expected == actual and pos == pulse
        assert pages(BASE["run"](doors, slots, end, (18,))[1]) == tail
        if extra == 0:
            assert end == start
            assert pages(prior[25, bid][:-1]) == opening
            assert pages(prior[25, bid][-1:]) == tail
    for bid in BIDS:
        start, before, _ = BASE["run"](doors, slots, hand, (25, bid))
        for block, (n, c, w, h) in BLOCKS.items():
            low, high = [tuple(m * x for x in block) for m in (n, n + 1)]
            a, b = (80, 14) if min(block) else (160, 280)
            _, _, _, snaps = service(
                start, before[-1][0], doors, slots, low, 0, 0, (a, a + b, a + 2 * b)
            )
            pump(
                snaps,
                block,
                reports[bid, low, 0, 0][1],
                reports[bid, high, 0, 0][1],
                c,
                w,
                h,
                doors,
            )


def audit():
    doors, slots, hand, _ = BASE["opening"]()
    assert BASE["audit"]() == (HERE.parent / "RECEIPT.json").read_text()
    original = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    for flip, panel in enumerate(raw_book()):
        order = [a[::-1] for a in slots] if flip else slots
        runs = inspect(panel, flip, order)
        intervention(runs, flip, order)
        physical(runs, doors, order, hand, {tuple(k): r for k, r in original[flip]})
    print("36 free records, 48 interventions. All 38 books, both priorities.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    audit()
