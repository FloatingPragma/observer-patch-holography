"""Pair the named observers' original and additional books by directed ordinal."""

from collections import Counter
from dataclasses import dataclass
import gzip
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
RIG = PARENT["RIG"]
CLOCK = 2
FLANK = 1


@dataclass(frozen=True)
class Block:
    start: int
    turn: int
    stop: int
    intake: tuple
    issues: tuple


def intakes(word):
    """Start at a receipt. Require a later receipt to close the last issue."""
    start = 0
    pending = None
    output = []
    for receiving, run in groupby(word, lambda op: op >= 3):
        group = tuple(run)
        stop = start + len(group)
        if receiving:
            pending = (start, tuple(op - 3 for op in group))
        elif pending is not None and stop < len(word):
            output.append(Block(pending[0], start, stop, pending[1], group))
        start = stop
    return output


def indices(word, op):
    return [i for i, item in enumerate(word) if item == op]


def bilateral(words, here, there, side):
    """The nth issue matches the nth receipt in the opposite notebook."""
    issue = indices(words[here], side)
    receipt = indices(words[there], 3 + side)
    return dict(zip(issue, receipt, strict=True))


def window(blocks, tick):
    clocks = [k for k, block in enumerate(blocks) if CLOCK in block.intake]
    k = clocks[tick - 1]
    span = blocks[k:k + 4]
    assert [b.intake.count(CLOCK) for b in span] == [1, 0, 1, 0]
    return span


def check_station(words, point, neighbours, tick, joint):
    word = words[point]
    span = window(intakes(word), tick)
    inc = [tuple(sorted(block.intake)) for block in span]
    out = [block.issues for block in span]
    if joint:
        assert inc == [(0, 1, 2), (1,), (2,), (0,)]
        assert out == [(2, 0, 1), (2,), (0,), (1,)]
    else:
        assert inc == [(1, 2), (0,), (1, 2), (0,)]
        assert out == [(2, 0), (1,), (2, 0), (1,)]
    # At each lobe cut, the next real issue identifies the next door.
    next_after = [span[j + 1].issues[0] for j in (0, 2)]
    assert next_after == [2 if joint else 1, 1]
    assert all(b.issues[0] == (a.issues[-1] + 1) % 3
               for a, b in zip(span, span[1:]))
    assert all(len(b.issues) == len(b.intake) for b in span)
    start, stop = span[0].start, span[-1].stop
    assert Counter(word[start:stop]) == dict.fromkeys(range(6), 2)

    # Independently match all twelve transfers on this window to real partners.
    forward = {}
    for side, neighbour in enumerate(neighbours(point)):
        forward[side] = bilateral(words, point, neighbour, side)
        arriving = set(bilateral(words, neighbour, point, side).values())
        assert sum(start <= k < stop for k in forward[side]) == 2
        assert sum(start <= k < stop for k in arriving) == 2
    flank = neighbours(point)[FLANK]
    flank_word = words[flank]
    receipts = [peer for local, peer in forward[FLANK].items() if start <= local < stop]
    # The flank can select both records by its own ordinal on this contact.
    enrolled = indices(flank_word, 3 + FLANK)
    assert receipts == enrolled[tick - 1:tick + 1]
    outcomes = []
    for position, receipt in enumerate(receipts):
        occasion, = (block for block in intakes(flank_word)
                     if block.start <= receipt < block.turn)
        triple = joint and position == 0
        assert sorted(occasion.intake) == ([0, 1, 2] if triple else [FLANK])
        assert occasion.issues == ((2, 0, 1) if triple else (FLANK,))
        payees = []
        for serial in range(occasion.turn, occasion.stop):
            side = flank_word[serial]
            payee = neighbours(flank)[side]
            other = bilateral(words, flank, payee, side)[serial]
            assert words[payee][other] == 3 + side
            payees.append(payee)
        outcomes.append(payees)
    return Counter(word[:start]), Counter(word[:stop]), outcomes


def main():
    original = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))
    extra = json.loads(gzip.decompress((HERE / "payees.json.gz").read_bytes()))
    assert set(original) == set(extra) == {f"202/44/{r}/{d}" for r in (0, 1) for d in (0, 1)}
    ids, _, neighbours = RIG["layout"](202)
    disc, xy, bearing = RIG["LAB"]["chart"](202, 0)
    homes = {point: home for home, point in xy.items()}
    points = set(ids)
    for point in RIG["STATIONS"]:
        points.update(neighbours(neighbours(point)[FLANK]))
    assert len(points) == len(ids) + 6
    ids = {point: disc.sparse(homes[point]) for point in points}

    for key, rows in original.items():
        delay = int(key.split("/")[-1])
        assert set(rows) == set(extra[key]) == {"blank", "left", "right", "both", "swapped"}
        reference = {}
        for arm in ("blank", "left", "right", "both", "swapped"):
            books = rows[arm]["books"]
            payees = extra[key][arm]
            assert not books.keys() & payees.keys()
            assert len(payees) == 6
            combined = books | payees
            assert {str(v) for v in ids.values()} == set(combined)
            words = {}
            for point, station in ids.items():
                raw = combined[str(station)]
                assert all(op < 6 for op in bytes.fromhex(raw))
                words[point] = tuple(PARENT["READ"]["decode"](
                    station // 2, bearing[homes[point]], False, raw))
            for i, point in enumerate(RIG["STATIONS"]):
                tick = 2 + 2 * i + delay
                before, after, outcomes = check_station(
                    words, point, neighbours, tick, arm in ("both", "swapped"))
                assert reference.setdefault(point, (before, after)) == (before, after)
                if i == 2:
                    paid = [[ids[q] for q in group] for group in outcomes]
                    assert paid == ([[62839, 62793, 62737], [62737]]
                                    if arm in ("both", "swapped") else [[62737], [62737]])
        # The six extra payees witness particular flank issues bilaterally.
        # Their own full books can also be scored without the flank journal.
        reverse = int(key.split("/")[2])
        first_differences = {}
        for name, blank in extra[key]["blank"].items():
            launched, = {extra[key][arm][name] for arm in ("both", "swapped", "left", "right")}
            if launched != blank:
                pairs = zip(bytes.fromhex(blank), bytes.fromhex(launched), strict=True)
                first_differences[name] = next(i for i, (a, b) in enumerate(pairs, 1) if a != b)
        assert first_differences == ({"62741": 854, "62839": 842} if reverse else {})
        print(key, "three matched two-lobe windows; three bilateral flank responses")
    print("12 matched comparisons, all five arms. Held flank and both exterior payees agree.")


if __name__ == "__main__":
    assert __debug__
    main()
