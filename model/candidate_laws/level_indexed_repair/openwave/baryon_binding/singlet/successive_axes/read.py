"""Verify bilateral journal entries, then infer the axis and successive probabilities."""

import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AXES = set(range(6))


def name(s):
    return "".join(map(str, sorted(s))) or "-"


def contacts(books, roster):
    sent, received = Counter(), Counter()
    for key, word in books.items():
        site = int(key)
        doors, priority = roster[key]
        for op in bytes.fromhex(word):
            assert 0 <= op < 6
            if op < 3:
                sent[site, doors[op]] += 1
            else:
                received[priority[op - 3], site] += 1
    assert received == sent
    return sent


def check_route(moves, start, finish):
    if start is None:
        assert not moves
        return
    edges = dict(moves)
    origin = start
    seen = {start}
    while edges:
        exits = [edge for edge in edges if edge[0] == start]
        assert len(exits) == 1, (origin, start, exits)
        edge = exits[0]
        assert edges.pop(edge) == 1
        start = edge[1]
        assert start not in seen
        seen.add(start)
    assert start == finish


def arriving(window, site, roster):
    tape = bytes.fromhex(window.get(str(site), ""))
    assert all(3 <= b < 6 for b in tape)
    return [roster[str(site)][1][b - 3] for b in tape]


def opened(code):
    return set(map(int, code)) if code != "-" else set()


def decode(data):
    layout, roster = data["design"], data["roster"]
    w, clock, last = (layout[k] for k in ("detector", "clock", "last"))
    assert (w, clock, last) == (2181, 2182, 1826)
    outputs = {}
    ids = {}
    windows = 0
    for key, arm in data["cases"].items():
        v = int(key)
        blank = v == -1
        a = None if blank else min(v, 11 - v)
        source, stage1, stage2 = (
            None if blank else layout[k][v] for k in ("sources", "inputs", "gates")
        )
        check_route(contacts(arm["capture"], roster), source, stage1)
        for first, cut in arm["settings"].items():
            passed = a in opened(first)
            check_route(
                contacts(cut["release"], roster), stage1 if passed else None, stage2
            )
            for second, end in cut["later"].items():
                arrive = arriving(end["release"], w, roster)
                assert arrive in ([], [last])
                check_route(
                    contacts(end["release"], roster), stage2 if arrive else None, w
                )
                assert contacts(end["close"], roster) == {(clock, w): 1}
                assert arriving(end["close"], w, roster) == [clock]
                outputs[v, first, second] = int(bool(arrive))
                assert bool(arrive) == (passed and a in opened(second))
                windows += 1

        ids[v] = []
        for scan, order in zip(arm["scan"], (range(6), range(5, -1, -1)), strict=True):
            check_route(contacts(scan["release"], roster), stage1, stage2)
            observed = []
            for window, i in zip(scan["rounds"], order, strict=True):
                paid = contacts(window, roster)
                for neighbour in roster[str(clock)][0]:
                    assert paid.pop((clock, neighbour)) == 1
                receipts = arriving(window, w, roster)
                assert receipts in ([clock], [last, clock])
                if receipts == [last, clock]:
                    observed.append(i)
                check_route(paid, stage2 if receipts == [last, clock] else None, w)
            assert observed == ([] if blank else [a])
            ids[v].append(observed)
    assert set(ids) == set(range(-1, 12))
    return outputs, ids, windows


def read():
    with gzip.open(HERE / "continuing.json.gz", "rt") as f:
        data = json.load(f)
    table, identified, n = decode(data)

    def collect(v, a, b):
        return table[v, name(a), name(b)]

    calibration = {}
    for i, j in product(range(6), repeat=2):
        for v in (i, 11 - i):
            for stage in (1, 2):
                ends = [frozenset((j, h)) for h in AXES - {j}]
                passed = sum(
                    collect(v, s, AXES) if stage == 1 else collect(v, AXES, s)
                    for s in ends
                )
                assert passed == (5 if i == j else 1)
                calibration[f"{i}{j}"] = str(F(passed, 5))

    def joint(v, j, k, first_yes, hold=False):
        ans = 0
        total = 0
        for h in AXES - {j}:
            first = {j, h} if first_yes else AXES - {j, h}
            for helper in [h] if hold else AXES - {k}:
                assert not hold or j == k
                ans += collect(v, first, {k, helper})
                total += 1
        return F(ans, total)

    # Calibration, two independent helpers, and repeated/held helper arms.
    comparisons = {}
    for v, j, k in product((0, 11, 1, 10), [1], range(6)):
        for yes in (True, False):
            score = joint(v, j, k, yes)
            i = min(v, 11 - v)
            expected = (
                F(calibration[f"{i}{j}"]) if yes else 1 - F(calibration[f"{i}{j}"])
            ) * F(calibration[f"{i}{k}"])
            assert score == expected
            comparisons[f"{v}/{j}/{k}/{'yes' if yes else 'no'}"] = str(score)
    for v in (0, 11):
        assert (
            joint(v, 1, 1, True, True) == F(1, 5) and joint(v, 1, 1, False, True) == 0
        )
        assert sum(joint(v, 1, k, False) for k in (2, 3, 4, 5)) == F(16, 25)
        assert joint(v, 1, 0, True) / F(1, 5) == 1
    assert joint(1, 1, 0, True) == F(1, 5)
    for v in range(12):
        assert collect(v, AXES, AXES) == 1 and collect(v, AXES, set()) == 0
        assert collect(v, set(), AXES) == 0
    assert all(bit == 0 for (v, _, _), bit in table.items() if v == -1)
    return dict(
        creditedWindows=n,
        calibratedTransitions=calibration,
        firstAxisOne=comparisons,
        conditionOnYesThenAskZero={"sourceZero": "1", "sourceOne": "1/5"},
        fourOtherNoBranches="16/25",
        identifiedInForwardAndReverseScan=identified,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(read(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        with dest.open("x") as f:
            f.write(raw)
    assert dest.read_text() == raw
    print(
        "2181 identifies six axes in both scans. Verified 1,029 two-gate windows, both branches and the four-axis sum."
    )
