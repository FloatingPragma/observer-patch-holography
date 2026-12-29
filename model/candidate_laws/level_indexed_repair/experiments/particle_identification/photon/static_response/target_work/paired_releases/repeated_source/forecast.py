"""Predict repeated pair identifications from the earlier single-release notebooks."""

from collections import Counter
from functools import lru_cache
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
HANDS = list(product(range(3), repeat=6))
ROUNDS = 76


@lru_cache
def singles():
    data = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    table = {}
    for hand, row in zip(HANDS, data["singles"], strict=True):
        for source, panel in enumerate(row):
            outgoing = [sum(b < 3 for b in bytes.fromhex(panel.get(str(j), ""))) for j in range(6)]
            after = tuple((h + count) % 3 for h, count in zip(hand, outgoing, strict=True))
            caught, = [j for j in range(6) if str(6 + j) in panel]
            table[hand, source] = (after, caught)
    return table


def send(hand, sources):
    exits = []
    for s in sources:
        hand, j = singles()[hand, s]
        exits.append(j)
    return hand, exits


def stable_hands():
    stable = set()
    for hand in HANDS:
        next_hand, exits = send(hand, range(6))
        assert sorted(exits) == list(range(6))
        fixed, second = send(next_hand, range(6))
        assert fixed == next_hand and sorted(second) == list(range(6))
        stable.add(fixed)
    assert len(stable) == 320
    return sorted(stable)


def primer(t):
    return (t // 3) % 6


def first_hit(hand, pair, primed=True):
    for t in range(ROUNDS):
        if primed:
            hand, _ = send(hand, [primer(t)])
        hand, exits = send(hand, pair)
        if exits[0] == exits[1]:
            assert pair[0] == pair[1] == exits[0]
            return t + 1
    return 0


def audit():
    stable = stable_hands()
    for hand in stable:
        for a in range(6):
            for b in range(a, 6):
                after, exits = send(hand, (a, b))
                rev, rev_exits = send(hand, (b, a))
                assert rev == after and sorted(exits) == sorted(rev_exits)
                assert after in STABLE_SET and singles()[hand, a][0] in STABLE_SET
                if exits[0] == exits[1]:
                    assert a == b == exits[0]
    tested = [(first_hit(h, (s, s)), HANDS.index(h), s) for h in stable for s in range(6)]
    assert min(t for t, _, _ in tested) == 1 and max(t for t, _, _ in tested) == ROUNDS
    # Without a primer each repeated-source map is a permutation with period 20.
    silent = []
    for h in stable:
        for s in range(6):
            after, hit = h, False
            for _ in range(20):
                after, exits = send(after, (s, s))
                hit |= exits[0] == exits[1]
            assert after == h
            if not hit:
                silent.append((HANDS.index(h), s))
    assert len(silent) == 480
    return min((i, s) for t, i, s in tested if t == ROUNDS), min(silent), Counter(t for t, _, _ in tested)


STABLE_SET = set(stable_hands())

if __name__ == "__main__":
    worst, silent, hits = audit()
    print(f"{hits.total()} prepared combinations, latest first identification {max(hits)}. "
          f"Native challenges (opening, source): last {worst}, silent without primer {silent}.")
