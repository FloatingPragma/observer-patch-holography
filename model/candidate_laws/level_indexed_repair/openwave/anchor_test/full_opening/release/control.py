"""Compare the companions of two deliveries using only earlier local readings."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
BASE = R["BASE"]
OLD = (21, 22, 32)
TEST = (3, 14, 16)
SIZES = (96, 102)
DIGEST = "c30daf8ce48254feb151dd9dfcce80d06944b13c1beb39015fffdc445532db67"
# Other payers alongside W at 22, then at 28.
FROM_2 = {3: ((), ()), 2: ((), (15,)), 1: ((13,), (15,))}
CLASS = {
    ((), ()): [3, 6, 7, 10, 20],
    ((), (15,)): [14, 23],
    ((13,), (15,)): [16, 19, 29, 30, 34],
}


def archive():
    raw = decompress((HERE / "control.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = json.loads(raw)
    assert [key for key, _ in rows] == [
        [flip, c, n]
        for flip in (False, True)
        for c in range(38)
        if c not in OLD
        for n in SIZES
    ]
    trials = {}
    journal = {}
    for (flip, c, n), ((a, b, released), digest) in rows:
        assert len(a) == len(b) == len(released) == 38
        trials[flip, c, n] = (a, b), released
        if c in TEST:
            assert len(digest) == 64 and journal.setdefault((flip, n), digest) == digest
        else:
            assert digest is None
    for flip, panel in enumerate(R["raw_book"]()):
        for (c, pair, tick, extra), (setup, released, _, _) in panel:
            if not extra and pair[0] == pair[1]:
                assert c in OLD and not tick and pair[0] in SIZES
                trials[bool(flip), c, pair[0]] = (setup,), released
    assert len(trials) == 152
    return trials


def decode(pages, doors, slots):
    # Local contacts are (issue?, peer). Each receipt also sees its entire
    # uninterrupted intake, its position within it, and its local entry index.
    words, receipts = [], []
    for u, page in enumerate(pages):
        word, reads = [], []
        for arrival, values in groupby(bytes.fromhex(page), lambda x: x >= 251):
            if arrival:
                group = tuple(slots[u][x - 251] for x in values)
                for k, v in enumerate(group):
                    reads.append((group, k, len(word)))
                    word.append((False, v))
            else:
                word.extend((True, doors[u][x - 248]) for x in values)
        words.append(word)
        receipts.append(reads)
    return words, receipts


def companions(receipts, u, number):
    groups = [g for g, k, _ in receipts[u] if g[k] == 35]
    group = groups[number - 1]
    assert group.count(35) == 1
    return tuple(sorted(v for v in group if v != 35))


def to_w(words, receipts, path, number):
    # Start after even the issue run closing the chosen intake. Follow
    # actual internal contacts, matching ordinals on each directed link.
    u = path[0]
    j = receipts[u][number - 1][2]
    while not words[u][j][0]:
        j += 1
    while words[u][j][0]:
        j += 1
    for u, v in zip(path, path[1:]):
        k = words[u].index((True, v), j)
        ordinal = words[u][:k].count((True, v))
        j = [i for i, x in enumerate(words[v]) if x == (False, u)][ordinal]
    assert path[-1] == 35
    return j + 1


def from_w(group):
    if len(group) == 2:
        return (13,), (15,)
    return ((13, 21), (31,)) if group == (22,) else ((), (15,))


def from_13(group):
    if len(group) == 1:
        assert group == (2,)
        return (13,), (15,)
    return ((), (15,)) if {2, 14} <= set(group) else ((), ())


def phase_word(n):
    # First five copies give the local test at contact 60.
    motif = [
        (False, 28),
        (True, 22),
        (False, 22),
        (True, 38),
        (False, 28),
        (True, 28),
        (False, 22),
        (True, 22),
        (False, 28),
        (True, 38),
        (False, 22),
        (True, 28),
    ]
    return motif * (n // 6)


def compare(trials, flip, n, doors, slots, hand):
    words, slices, classes = {}, {}, defaultdict(list)
    common = trials[flip, 3, n][1][35]
    decoders = [[], []]
    for c in range(38):
        setup, pages = trials[flip, c, n]
        start, before, _ = BASE["run"](doors, slots, hand, (25, c))
        if c in OLD:
            assert R["pages"](before) == setup[0]
        else:
            assert tuple(R["pages"]([row]) for row in before) == setup
        end, reproduced, pulse, _ = R["service"](
            start, before[-1][0], doors, slots, (n, n), 0, 0
        )
        assert pulse is None and end == start and pages == reproduced
        book, receipts = decode(pages, doors, slots)
        words[c] = book[35]
        outcomes, old_hits = [], []
        for j in range(4):
            target = (
                companions(receipts, 22, 12 + 2 * j),
                companions(receipts, 28, 11 + 2 * j),
            )
            outcomes.append(target)
            group, _, pos = receipts[35][32 + 6 * j]
            old_hits.append(from_w(group) == target)
            if c in OLD:
                assert group == {21: tuple(slots[35]), 22: (22,), 32: (28,)}[c]
                # The first issue that closes W's intake is the dispatch
                # to 28 itself. The following dispatch is to 22.
                k = pos
                while not book[35][k][0]:
                    k += 1
                assert book[35][k] == (True, 28)
                assert book[35][:k].count((True, 28)) == 10 + 2 * j
                assert book[35][:k].count((True, 22)) == 11 + 2 * j
                next_issue = next(v for debit, v in book[35][k + 1 :] if debit)
                assert next_issue == 22 and old_hits[-1]
        if all(old_hits):
            decoders[0].append(c)
        size = len(receipts[2][5][0])
        if outcomes == [FROM_2[size]] * 4:
            decoders[1].append(c)
        if c in (23, 29):
            assert size == {23: 3, 29: 2}[c] and outcomes[0] != FROM_2[size]
        if c in TEST:
            assert size == {3: 3, 14: 2, 16: 1}[c]
            assert outcomes == [FROM_2[size]] * 4 and pages[35] == common
            assert to_w(book, receipts, (2, 13, 22, 35), 6) <= 11
        if words[c][:60] == phase_word(n)[:60]:
            assert not any(part[35] for part in setup)
            assert words[c][:68] == phase_word(n)[:68]
            local = receipts[13][10][0]
            paired = len(receipts[33][0][0]) == 2
            assert paired == (c == 11)
            assert not paired or local == (2,)
            # Adaptive two-bit comparison on all thirteen matching prefixes.
            if len(local) == 1:
                assert local == (2,)
                answer = ((13,), () if paired else (15,))
            else:
                answer = ((), (15,) if {2, 14} <= set(local) else ())
            assert outcomes == [answer] * 4
            assert to_w(book, receipts, (13, 22, 35), 11) <= 15
            assert to_w(book, receipts, (33, 24, 27, 36, 31, 28, 35), 1) == 17
        if pages[35] == common:
            assert book[35] == phase_word(n)
            assert c != 35 and len(receipts[35]) == n
            assert len(book[35]) == 2 * n
            answer = from_13(receipts[13][10][0])
            assert outcomes == [answer] * 4
            classes[answer].append(c)
            slices[c] = receipts
            assert [i + 1 for i, event in enumerate(book[35]) if event == (True, 28)][
                10
            ] == 66
            assert [i + 1 for i, event in enumerate(book[35]) if event == (True, 22)][
                11
            ] == 68
        if c == 11:
            assert outcomes == [((13,), ())] * 4
    assert classes == CLASS
    assert decoders == [
        [1, 2, 14, 15, 21, 22, 23, 32],
        [1, 2, 3, 6, 7, 10, 13, 14, 16, 19, 20, 21],
    ]
    # On this screen compare every single intake at a fixed receipt number.
    # Give even the position within the intake, without the earlier history.
    labels = {c: answer for answer, bids in classes.items() for c in bids}
    winners = []
    for u in range(38):
        for j in range(11):
            reports = defaultdict(set)
            for c in labels:
                reports[slices[c][u][j][:2]].add(labels[c])
            if all(len(values) == 1 for values in reports.values()):
                winners.append((u, j + 1))
    assert winners == [(13, 11)]
    # W can recognize this class locally in time for the second repeat.
    cut = 69 + int(flip)
    for length, expected in (
        (60, set(labels) | {11}),
        (cut - 1, set(labels) | {11}),
        (cut, set(labels)),
    ):
        assert {
            c for c, w in words.items() if w[:length] == words[3][:length]
        } == expected
    assert words[3][77] == (True, 28) and words[3][79] == (True, 22)
    assert words[3][:77].count((True, 28)) == 12
    assert words[3][:79].count((True, 22)) == 13
    print("Reversed", flip, "each source", n, "W prefix", cut, "groups", dict(classes))


def joint(trials, doors, order):
    """Make the two predictions together on copies with the same opening."""
    arm = run_path(str(HERE / "whole" / "read.py"))
    raw = decompress((HERE / "whole" / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == arm["DIGEST"]
    table, rows = json.loads(raw)
    assert [r[:5] for r in rows] == [
        [f, *job] for f in (False, True) for job in arm["cases"]()
    ]
    seen = defaultdict(set)
    prefixes = defaultdict(dict)
    for flip, n, bid, tick, dose, cut, before, after in rows:
        setup, pages = trials[flip, bid, n]
        recorded = [table[j] for j in after]
        if not dose:
            assert recorded == pages
            continue
        assert bid in arm["BIDS"]
        assert [table[j] for j in before] == [
            "".join(z) for z in zip(*setup, strict=True)
        ]
        slots = [row[::-1] for row in order] if flip else order
        x, y, _ = arm["prior"](pages, doors, slots, flip)
        word, receipts = decode(pages, doors, slots)
        g = receipts[13][10][0]
        z = int({2, 14} <= set(g))
        stop = receipts[35][9][2] + 1
        assert to_w(word, receipts, (13, 22, 35), 11) <= stop
        assert pages[35][: 2 * stop] == recorded[35][: 2 * stop]
        companions_at_both = tuple(
            companions(receipts, u, k) for u, k in [(22, 12), (28, 11)]
        )
        both = x and not y
        assert companions_at_both == ((13,) if both else (), (15,) if both or z else ())
        w, r = decode(recorded, doors, slots)
        s = w[35]
        u = 2 * tick + 24 + int(flip)
        v = 2 * n - 16 + int(flip)
        prefixes[flip, n, tick, dose][bid] = s
        if dose != 3:
            continue
        assert r[35][tick + 4][2] + 4 < u
        # A local adaptive read after the pulse, in one-based contacts.
        if (x, y) == (0, 1):
            assert z == int(s[u - 1] == (False, 22))
        elif (x, y) == (1, 1):
            assert z == int(s[v - 1] != (False, 22))
        else:
            assert z == 0
        pulse = tuple(
            arm["grouped"](bytes.fromhex(recorded[35]), i) for i in (tick + 1, tick + 5)
        )
        assert pulse == (x, y)
        assert (x, y, z) == EXPECTED[bid]
        seen[flip, n, tick].add((companions_at_both, pulse))
    assert len(seen) == 8 and all(len(group) == 6 for group in seen.values())
    assert len(prefixes) == 24
    for (flip, n, tick, dose), words in prefixes.items():
        if dose == 1:
            assert words[3] == words[23]
        elif dose == 2:
            assert words[7] == words[16]
        else:
            v = 2 * n - 16 + int(flip)
            assert words[7][: v - 1] == words[14][: v - 1]
            reports = {}
            for b, w in words.items():
                assert reports.setdefault(tuple(w[:v]), EXPECTED[b]) == EXPECTED[b]
    print("Six free and pulsed answers in every setting")


EXPECTED = {
    c: tuple(map(int, word))
    for word, bids in (
        ("000", [10]),
        ("010", [3, 6]),
        ("011", [23]),
        ("100", [16, 19, 29, 30, 34]),
        ("110", [7, 20]),
        ("111", [14]),
    )
    for c in bids
}


def check():
    doors, order, hand, _ = BASE["opening"]()
    trials = archive()
    joint(trials, doors, order)
    for flip in (False, True):
        slots = [row[::-1] for row in order] if flip else order
        for n in SIZES:
            compare(trials, flip, n, doors, slots, hand)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
