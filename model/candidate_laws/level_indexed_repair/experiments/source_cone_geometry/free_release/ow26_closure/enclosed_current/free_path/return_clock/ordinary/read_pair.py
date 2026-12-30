"""Audit the local clock, original pages and extra payer against bilateral records."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = run_path(str(HERE / "paired_plan.py"))
SIGNAL = run_path(str(HERE / "listen.py"))
PRE = PLAN["PRE"]
read_path = SIGNAL["LAB"]["FREE"]["recorded_route"]


def period(word, fast):
    """Eliminate the common slow phase from every strict fast-mark bracket."""
    assert word.count(fast) == 90 and word.count(8-fast) == 30
    assert len(word) == 120
    before = [word[:j].count(fast) for j, t in enumerate(word) if t != fast]
    assert all(v - u == 3 for u, v in zip(before, before[1:]))
    # Fast marks are dated 0,...,89. A slow entry with k earlier fast
    # marks lies between k-1 and k, dropping the missing end at k=0 or 90.
    lower = [Fraction(0)]
    upper = []
    for i, j in combinations(range(len(before)), 2):
        a, b = before[i], before[j]
        if a < 90 and b > 0:
            lower.append(Fraction(b - 1 - a, j - i))
        if a > 0 and b < 90:
            upper.append(Fraction(b - a + 1, j - i))
    lo, hi = max(lower), min(upper)
    assert lo < 3 < hi
    return lo, hi


def alternating(fast, first, turns):
    """At each fast issue the divider can pay at its registered phase."""
    for k in range(1, turns+1):
        for slot in (3, 5):
            if slot == fast or k in range(first, turns+1, 3):
                yield slot


def count(words, direct):
    """Use only the launcher up to its return. Infer the phase before release."""
    tags = bytes.fromhex(words["2"])
    prefix = tags[:next(i for i, x in enumerate(tags) if x % 8 == 4)+1]
    launch = prefix.index(8)  # label 1, outgoing door zero
    before = prefix[:launch]
    phase = before.index(8-direct) + int(direct == 5)
    assert 1 <= phase <= 3
    assert before == bytes(alternating(direct, phase, 11))
    during = prefix[launch+1:-1]
    marks = during.count(direct) + int(direct == 5)
    assert marks > 0
    return phase, marks, during


def slow_prediction(direct, phase, marks):
    # The receipt from 9 interrupts the last group between 1 and 11.
    train = list(alternating(direct, phase, 11+marks))
    first = len(list(alternating(direct, phase, 11)))
    if train[-1] == 5:
        train.pop()
    return bytes(train[first:])


def decode(answer):
    mask, words = answer
    pairs = []
    for slot, packed in zip(PLAN["PAIR_BITS"], words, strict=True):
        if packed:
            credit, author = divmod(packed, 1 << 32)
            assert author and credit and slot & mask == slot
            pairs.append((slot, (author-1, credit)))
    return mask, tuple(sorted(pairs))


def payer(stages, roster):
    for stage in stages:
        for x in bytes.fromhex(stage.get("83", "")):
            if x % 8 >= 3:
                return roster[83][1][x % 8 - 3]
    raise ValueError("Missing receipt at 83")


def ledger(books, roster, fast, live):
    """Balance each open account. Every ordinary payment has two local copies."""
    feeder, slow = (22, 11) if fast == 1 else (4, 1)
    # Collect deposits from both clocks and from the two unused feeder doors.
    drivers = {fast, feeder, slow}
    side = defaultdict(list)
    other = defaultdict(list)
    ordinary = defaultdict(bytearray)
    delta = Counter({fast: 270, feeder: 270, 2: int(live)})
    collected = 0
    for home, tape in books.items():
        h = int(home)
        for tag in bytes.fromhex(tape):
            slot = tag % 8
            assert slot < 6
            if slot < 3:
                u, v = h, roster[h][0][slot]
                delta[u] -= 1
                if u in drivers and (u, v) != (feeder, slow):
                    collected += 1
                else:
                    delta[v] += 1
                side[u, v].append(tag//8)
            else:
                u, v = roster[h][1][slot-3], h
                other[u, v].append(tag//8)
            if u not in drivers:
                ordinary[home].append(tag)
    assert side == other and collected == 540 + int(live)
    assert all(d == 0 for d in delta.values())
    return {h: b.hex() for h, b in ordinary.items()}


def control(paths, roster):
    """Remove only the post-return tail from the free copy, retaining 2's exit."""
    result = {}
    for h, word in paths.items():
        events = bytearray()
        for tag in bytes.fromhex(word):
            t = tag % 8
            u = int(h) if t < 3 else roster[int(h)][1][t-3]
            if u not in (11, 24):
                events.append(tag)
        if events:
            result[h] = events.hex()
    return result


def compare(row, order, roster, sink, prior):
    stages = [*row["prep"], row["free"]]
    tracks = []
    tags = defaultdict(int, {h: 1 << i for i, h in enumerate(PLAN["LABELS"])})
    for start, stage in zip((*order, 2), stages, strict=True):
        route, _ = read_path(start, SIGNAL["strip"](stage), roster, sink)
        SIGNAL["verify_payload"](route, stage, roster, tags)
        tracks.append(route)
    path = PLAN["first"](tracks)
    expected = control(row["free"], roster)
    observed = []
    bounds = []
    for fast, inlet in ((1, 3), (11, 5)):
        run = row[str(fast)]
        assert ledger(run["alone"], roster, fast, False) == {}
        assert ledger(run["words"], roster, fast, True) == expected
        alone = bytes.fromhex(run["alone"]["2"])
        bounds.append(period(alone, inlet))
        phase, marks, actual = count(run["words"], inlet)
        assert alone == bytes(alternating(inlet, phase, 90))
        assert actual == slow_prediction(inlet, phase, len(path)//2)
        assert run["answer"] == row["answer"]
        answer = (marks, *decode(run["answer"]))
        observed.append((answer, payer([*row["prep"], run["words"]], roster)))
    assert observed[0] == observed[1] == PLAN["predict"](tracks, prior)
    return tracks, (observed[0], path), bounds


def check():
    raw = PRE["load"](HERE / "paired.json.gz")
    books, trials = PLAN["passages"]()
    prior = PLAN["receipts"](books)
    _, roster, sink, _, _ = PRE["setup"](PRE["KEY"], 3, 96)
    rows, bounds = {}, []
    for name, row in raw.items():
        order = tuple(map(int, name.split("/")))
        tracks, answer, intervals = compare(row, order, roster, sink, prior)
        assert tracks == trials[order] and order not in rows
        rows[order] = answer
        bounds.extend(intervals)
    assert rows.keys() == trials.keys()
    print(len(rows), "clock pairs", PLAN["assess"](rows))
    assert Counter(bounds) == {
        (Fraction(86, 29), Fraction(88, 29)): 480,
        (Fraction(86, 29), Fraction(85, 28)): 154,
    }
    print("Period bounds", Counter(bounds))
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
