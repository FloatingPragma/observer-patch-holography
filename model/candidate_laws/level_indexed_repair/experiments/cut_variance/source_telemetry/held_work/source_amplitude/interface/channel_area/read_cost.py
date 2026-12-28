"""Read paid digits from two local admission lists and verify finite block rates."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from math import comb, log2, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from disjoint_cuts import A, B, CUT, book, incidence, load
from cut_variance.source_telemetry.held_work.verify import after_source


def received_word(home, peer, state, events, marks):
    marks = [int(v) for v in marks]
    assert marks == sorted(marks)
    home_events = [e for e in events if e[0] == home]
    slot = 3 + state[home]["priority"].index(peer)
    receipts = [e for e in home_events if e[3] == slot]
    windows = [sum(a < e[1] <= b for e in receipts) for a, b in zip(marks, marks[1:])]
    assert sum(windows) == len(receipts)
    assert all(v in (0, 1) for v in windows)
    digits, blank = [], False
    for a, b in zip(windows[::2], windows[1::2], strict=True):
        assert a + b <= 1
        if a + b:
            assert not blank
            digits.append(str(b))
        else:
            blank = True
    return "".join(digits), [[list(e[4]), e[1], e[2]] for e in receipts]


def verify_region(state, records, members, root, leaves):
    depth, queue = {root: 0}, [root]
    for h in queue:
        for u in state[h]["near"]:
            if u in members and u not in depth:
                depth[u] = depth[h] + 1
                queue.append(u)
    assert set(depth) == members
    for h in reversed(queue):
        value = leaves.get(h, 0)
        history = [e for e in records if e[0] == h]
        outgoing = [e for e in history if e[3] < 3]
        prefix = [e for e in history if not outgoing or e[1] < outgoing[0][1]]
        for u in state[h]["near"]:
            if depth.get(u) == depth[h] + 1:
                peer_slot = 3 + state[h]["priority"].index(u)
                arrivals = sum(e[3] == peer_slot for e in prefix)
                assert 1 <= arrivals <= 3
                value += arrivals - 1
        if h == root:
            return value
        assert Counter(e[3] for e in outgoing) == {j: 1 + value for j in range(3)}


def arm(state, raw, mode):
    records, _, _, sent, hit, _, _ = incidence(state, book(raw["words"]))
    assert sent.keys() == hit.keys()
    balance = Counter({h: 9 for h in A | B})
    balance.update({15: 3, 30: 7})
    for t, i in sent.items():
        balance[records[i][0]] -= 1
        balance[records[hit[t]][0]] += 1
    assert sum(balance.values()) == 217 and min(balance.values()) >= 0
    assert {str(h): n for h, n in balance.items() if n} == raw["holdings"]
    leaves = {h: state[h]["debit"] - state[h]["credit"] - 3 for h in (0, 2, 4, 6)}
    assert set(leaves.values()) <= {0, 1}
    x = verify_region(state, records, A, 15, leaves)
    y = verify_region(state, records, B, 30, leaves)
    assert x == leaves[4] + leaves[6] and y == leaves[0] + leaves[2]
    assert len(raw["marks"]["15"]) == 3 and len(raw["marks"]["30"]) == 7
    hint, hint_tickets = received_word(15, 30, state, records, raw["marks"]["15"])
    word, word_tickets = received_word(30, 15, state, records, raw["marks"]["30"])
    assert hint == str(0 if mode == "blind" else y % 2)
    favored = (int(hint) + (mode == "opposite")) % 2
    decoder = ({"00": 0, "01": 1, "10": 2}, {"100": 0, "0": 1, "101": 2})[favored]
    assert decoder[word] == x
    assert len(word) == 2 + (x % 2 == 0) - (x % 2 == favored)
    for h, digits in ((30, 1), (15, len(word))):
        issues = Counter(e[3] for e in records if e[0] == h and e[3] < 3)
        assert issues == {door: digits for door in range(3)}
        # The three-door rotation restores the original next port in every arm.
        assert len([e for e in records if e[0] == h and e[3] < 3]) % 3 == 0
    return (
        x,
        y,
        len(word),
        dict(hint=hint, word=word, hintTickets=hint_tickets, wordTickets=word_tickets),
    )


def block_length(xs, ys, matched=True):
    favored = sum((x % 2 == y % 2) == matched for x, y in zip(xs, ys, strict=True))
    return 2 * len(xs) + sum(x % 2 == 0 for x in xs) - (3**favored).bit_length() + 1


def block_check(n):
    cases = list(product(range(3), repeat=n))
    for ys in cases:
        for matched in (True, False):
            lengths = [block_length(xs, ys, matched) for xs in cases]
            assert sum(Fraction(1, 2**ell) for ell in lengths) <= 1
            # Allocate consecutive disjoint dyadic intervals in [0,1).
            cursor = Fraction(0)
            decoder = {}
            for length, xs in sorted(zip(lengths, cases)):
                first = cursor * 2**length
                assert first.denominator == 1
                word = format(first.numerator, f"0{length}b")
                assert len(word) == length and not any(
                    word[:k] in decoder for k in range(1, length + 1)
                )
                decoder[word] = xs
                cursor += Fraction(1, 2**length)
            assert set(decoder.values()) == set(cases) and cursor <= 1


def slope(n):
    # Fixed code favorable to equal parity; the reference has q=3/4.
    levels = [(3**k).bit_length() - 1 for k in range(n + 1)]
    jumps = [b - a for a, b in zip(levels, levels[1:])]
    assert set(jumps) <= {1, 2}
    result = -Fraction(
        sum(comb(n - 1, k) * 3**k * j for k, j in enumerate(jumps)), 2 * 4 ** (n - 1)
    )
    assert abs(float(result) + log2(3) / 2) <= 1 / sqrt(3 * n)
    return result


def read():
    src = load(CUT / "nested_sources/books-202-1501.json.gz")
    opening = {int(k): v for k, v in src["sites"].items()}
    runs = load(HERE / "books.json.gz")
    assert set(runs) == set(map(str, range(16)))
    responses = defaultdict(dict)
    multiplicities = Counter()
    examples = {}
    for m in range(16):
        state = after_source(
            opening, book(src["modes"]["location"]["runs"][str(m)]["words"])
        )
        assert set(runs[str(m)]) == {"equal", "opposite", "blind"}
        for mode, raw in runs[str(m)].items():
            x, y, length, example = arm(state, raw, mode)
            assert (x + y) % 2 == m.bit_count() % 2
            responses[mode][m] = length
            if mode == "equal":
                multiplicities[x, y] += 1
                if (x, y) in ((0, 1), (1, 1)) and str((x, y)) not in examples:
                    examples[str((x, y))] = dict(mask=m, **example)
    weights = (1, 2, 1)
    assert multiplicities == {
        (x, y): w * v for x, w in enumerate(weights) for y, v in enumerate(weights)
    }
    stats = {}
    for mode, row in responses.items():
        intercept = Fraction(sum(row.values()), 16)
        rate = Fraction(sum((-1) ** m.bit_count() * v for m, v in row.items()), 16)
        assert intercept == 2
        assert (
            rate
            == {"equal": Fraction(-1, 2), "opposite": Fraction(1, 2), "blind": 0}[mode]
        )
        matched = [row[m] for m in (0, 9, 1, 8)]
        change = Fraction(sum(matched[:2]) - sum(matched[2:]), 2)
        assert change == 2 * rate
        stats[mode] = dict(
            meanAtHalf=str(intercept + rate / 2),
            slope=str(rate),
            masks_0_9_1_8=matched,
            fourArmSlope=str(change),
        )
    for n in (1, 2, 3):
        block_check(n)
    slopes = {str(n): round(float(slope(n)), 10) for n in (1, 2, 8, 32, 128, 512)}
    return dict(
        opening=1501,
        measuredArms=48,
        counts=[[x, y, n] for (x, y), n in sorted(multiplicities.items())],
        examples=examples,
        nativeForwardPayments=stats,
        independentBlockSlopeInBits=slopes,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(read(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(data)
    assert data == path.read_text()
    print("48 native count words and the finite source-coding bounds checked.")
