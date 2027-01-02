"""Calibrate on the original purchases, then open the 162-grant scan archive."""

from collections import Counter
from functools import cache
from gzip import decompress
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SCAN = run_path(str(HERE / "scan.py"))
S = SCAN["BASE"]
WIN = (28, -22, 22, -38)
CORE = S["PREPS"] + ((25,), (25, 21), (25, 22), (25, 32))


def bid(doors, slots, hand):
    """Return a minimum bid, or None if no bid silent at W can win."""
    assert doors[35] == [22, 38, 28]
    if hand[35] != 0:
        return None

    def works(donors):
        _, records, _ = S["run"](doors, slots, hand, donors + (18,))
        return all("35" not in r[1] for r in records[:-1]) and tuple(
            S["read_w"](records[-1], doors, slots)
        ) == WIN

    if works(()):
        return ()
    for donor in range(38):
        if works((donor,)):
            return (donor,)
    # This witness is used only after exhausting the empty bid and all singles.
    assert works((0, 2))
    return (0, 2)


def predict():
    """Produce the lookup tables without reading a byte from the new archive."""
    doors, slots, hand, _ = S["opening"]()
    old = json.loads(decompress((HERE / "books.json.gz").read_bytes()))[0]
    panel = {tuple(k): records for k, records in old}
    payer, target, bids = {}, {}, {}
    for p, n in SCAN["programs"]():
        if n:
            continue
        ready, prior, _ = S["run"](doors, slots, hand, p)
        assert prior == panel[p][:-1]
        next_hand, run, _ = S["run"](doors, slots, ready, SCAN["SCAN"])
        assert next_hand == ready
        payer[p] = tuple(
            slots[1][op - 251]
            for _, w in run
            for op in bytes.fromhex(w.get("1", ""))
            if op >= 251
        )
        target[p] = tuple(S["read_w"](panel[p][-1], doors, slots))
        bids[p] = bid(doors, slots, ready)
    return payer, target, bids


def shortest(words, outcome, limit):
    """Smallest fixed subset of payer positions separating different answers."""
    required = 0
    masks = [0] * limit
    for p, q in combinations(words, 2):
        if outcome[p] == outcome[q]:
            continue
        bit = required + 1
        required |= bit
        for i in range(limit):
            if words[p][i] != words[q][i]:
                masks[i] |= bit

    # Every solution must cover each pair with unequal targets. Try an
    # uncovered pair having few candidate positions first.
    pairs = sorted(
        (1 << i for i in range(required.bit_length())),
        key=lambda b: sum(bool(m & b) for m in masks),
    )

    @cache
    def cover(need, budget):
        if not need:
            return ()
        if not budget:
            return None
        pivot = next(b for b in pairs if need & b)
        for k, m in enumerate(masks, 1):
            if m & pivot:
                r = cover(need & ~m, budget - 1)
                if r is not None:
                    return tuple(sorted((k, *r)))
        return None

    for n in range(1, limit + 1):
        got = cover(required, n)
        if got:
            return got
    raise AssertionError("different tasks have identical words")


def lookup(words, target, keep):
    table = {}
    for p, w in words.items():
        k = tuple(w[i - 1] for i in keep)
        assert table.setdefault(k, target[p]) == target[p]
    return table


def audit():
    assert S["audit"]() == (HERE / "RECEIPT.json").read_text()
    known, probe, bids = predict()
    prices = {p: len(t) if t is not None else None for p, t in bids.items()}
    identify = {p: p if v == WIN else None for p, v in probe.items()}
    assert {p for p, w in probe.items() if w == WIN} == set(CORE[3:4] + CORE[5:])
    assert Counter(prices.values()) == {0: 4, 1: 25, 2: 1, None: 13}
    assert all((prices[p] == 0) == (w == WIN) for p, w in probe.items())
    key = shortest(known, identify, 52)
    cost = shortest(known, prices, 109)
    assert key == (16, 34, 43, 52)
    assert cost == (40, 43, 49, 79, 94, 109)
    all_tests = [
        (known, identify, key),
        (known, prices, cost),
        (known, probe, tuple(range(1, 110))),
        ({p: known[p] for p in CORE}, {p: p for p in CORE}, tuple(range(1, 35))),
    ]
    tests = [(lookup(w, t, keep), t, keep) for w, t, keep in all_tests]
    # Only now open the scan archive. The decoder gets just the specified payers.
    observed = SCAN["audit"]()
    assert observed == known
    for table, target, keep in tests:
        for p, value in target.items():
            assert table[tuple(observed[p][i - 1] for i in keep)] == value
    controls = [
        ((25,), (25, 32), 34, (4, 2)),
        ((25, 14), (25, 21), 52, (2, 4)),
        ((25, 10), (25, 15), 109, (10, 2)),
    ]
    for a, b, k, answer in controls:
        assert observed[a][: k - 1] == observed[b][: k - 1]
        assert (observed[a][k - 1], observed[b][k - 1]) == answer
        assert probe[a] != probe[b] and prices[a] != prices[b]
    print("52 for the four successes, 109 for all probe words and minimum prices")
    print("Shortest fixed lists by those deadlines", key, cost)
    print("Price counts", Counter(prices.values()))
    return bids


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Use assertions. --native also buys each job at its minimum.")
    offers = audit()
    if sys.argv[1:]:
        experiment = run_path(str(HERE / "scan_native.py"))
        doors, slots, hand, _ = S["opening"]()
        for flip in (False, True):
            initial = experiment["prepare"](
                0, placement=1, seed=5007, stock=4, reverse_priority=flip
            )
            parent = experiment["Settlement"](initial).advance()
            incoming = [v[::-1] for v in slots] if flip else slots
            for p, offer in offers.items():
                if offer is None:
                    continue
                program = p + SCAN["SCAN"] + offer + (18,)
                _, expected, _ = S["run"](doors, incoming, hand, program)
                for rev in (False, True):
                    _, actual = experiment["trial"](parent, p, 0, rev, donors=offer)
                    assert actual == expected
                    assert tuple(S["read_w"](actual[-1], doors, incoming)) == WIN
        print("30 winning minimum bids checked on both priorities and traversals.")
