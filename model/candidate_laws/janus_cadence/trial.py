"""Frozen clock, passive return and single-turnaround experiments."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ..janus_carry.reader import signals
from ..janus_carry.trial import check, encoded, neighbours
from . import law, readings

RECORD = Path(__file__).with_name("results.json")
A = sum(1 << i for i in (3, 7, 11, 15, 19, 20, 22, 24, 25, 32, 34, 40, 41, 48, 50))
B = sum(1 << i for i in (0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14, 16, 17, 18))
C = 0x66666
ARMS = {"plain": 0, "A": A, "B": B, "C": C, "free": None}


class Batch:
    def __init__(self, first, level=1):
        self.first = first
        self.level = level
        self.count = 0
        self.pages = sha256()
        self.journals = sha256()

    def run(self, opening=None, launch=None, detector=None):
        _, columns = self.settle(opening, launch, detector)
        return columns

    def settle(self, opening=None, launch=None, detector=None):
        seed = self.first + self.count
        self.count += 1
        books = law.settle(
            self.level, seed, order=seed % 3, opening=opening, launch=launch, detector=detector
        )
        near = neighbours(self.level)
        check(books, near)
        self.pages.update(encoded(books))
        self.journals.update(sha256(repr(books).encode("ascii")).digest())
        u, *columns = signals(books)
        assert opening is None or u == opening
        assert launch is None or columns[0] == launch
        if detector is None:
            assert tuple(columns) == readings.forecast(near, u, columns[0], len(columns))
        return books, columns

    def receipt(self, scores):
        return dict(first=self.first, count=self.count, pages=self.pages.hexdigest(),
                    journals=self.journals.hexdigest(), scores=scores)


def score(columns, centre):
    five = readings.masks(centre)[:2]
    four = readings.masks(centre)[2:]
    first, second = [readings.project(c, five) for c in columns[:2]]
    initial = readings.project(columns[0], four)
    repeat = readings.rate(first, second)
    score = Counter()
    if not repeat:
        score["invalid" if any(first) else "quiet"] += 1
        return score
    score[f"rate_{repeat}"] += 1
    score["four_active"] += initial[1]
    target = list(readings.predict(first, initial, repeat, len(columns)))
    unchanged = list(readings.predict(first, initial, 1, len(columns)))
    for i, c in enumerate(columns[1:], 1):
        if i >= 2:
            score["five_errors"] += readings.project(c, five) != target[i][0]
        observed = readings.project(c, four)[0]
        score["four_errors"] += observed != target[i][1][0]
        score["unchanged_errors"] += observed != unchanged[i][1][0]
    return score


def clocks(arm):
    batch = Batch(14700000 + 1000 * list(ARMS).index(arm))
    totals = {str(h): Counter() for h in (0, 58)}
    for _ in range(32):
        columns = batch.run(ARMS[arm])
        for h, counts in totals.items():
            counts.update(score(columns, int(h)))
    return batch.receipt(totals)


def trace(columns, h):
    return "".join(str(c >> h & 1) for c in columns)


def passive():
    panels = []
    receipts = {}
    for i, arm in enumerate(("A", "B")):
        batch = Batch(14705000 + 1000 * i)
        panel = [batch.run(ARMS[arm], 1 << h) for h in range(80)]
        for j in range(80):
            for h in range(j):
                assert trace(panel[j], h) == trace(panel[h], j)
        panels.append(panel)
        receipts[arm] = batch.receipt({"at_20": trace(panel[20], 20),
                                      "to_23": trace(panel[20], 23)})
    differences = 0
    for h, (left, right) in enumerate(zip(*panels, strict=True)):
        assert trace(left, h) == trace(right, h)
        differences += sum((a ^ b).bit_count() for a, b in zip(left, right, strict=True))
    receipts["changed_entries"] = differences
    return receipts


def changed(left, right):
    return next((i for i, (a, b) in enumerate(zip(left, right, strict=True)) if a != b), None)


def active(arm):
    batch = Batch(14707000 if arm == "A" else 14708000)
    results = {}
    for home, peer in ((20, 23), (23, 20)):
        traces = []
        for launch in (1 << home, 0):
            for wait in (0, 1, 2):
                detector = (peer, wait) if wait else None
                traces.append(trace(batch.run(ARMS[arm], launch, detector), home))
        assert traces[3:] == ["0" * 11] * 3
        results[str(home)] = dict(
            signal=traces[:3], first=[changed(traces[0], t) for t in traces[1:3]],
            empty=traces[3:]
        )
    return batch.receipt(results)


def small():
    batch = Batch(14709000, level=0)
    for _ in range(16):
        batch.run()
    return batch.receipt({})


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    return dict(
        clocks={arm: clocks(arm) for arm in ARMS}, passive=passive(),
        active={arm: active(arm) for arm in ("A", "B")}, small=small()
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
