"""Reconstruct the signed pair and the paid alarm from observer records alone."""

from bisect import bisect_left
from collections import Counter
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
import gzip
import json


HERE = Path(__file__).resolve().parent
SETUP = run_path(str(HERE / "acquire.py"))
LAB = SETUP["LAB"]
TRAIN = "a12b0fa64723095cd07c83d47348021f94b432818ac389cc4839e2343a351e38"
HELD = "01ebbf129eea8b563366bc9f6cb8a577b1c8b8e2a5f431420c52995f32765749"
MASKS = (3, 6, 9, 12)
DATES = range(3, 28, 3)


class Reader:
    def __init__(self, word, marks):
        self.marks = marks
        self.payers = []
        self.close = {}
        self.triples = set()
        n = 0
        pending = []
        for incoming, group in groupby(bytes.fromhex(word), lambda b: b % 8 >= 3):
            if incoming:
                pending = [b % 8 - 3 for b in group]
                self.payers.extend(enumerate(pending, start=1))
                n += len(pending)
            elif pending:
                self.close.update(dict.fromkeys(range(n - len(pending) + 1, n + 1), n))
                if sorted(pending) == [0, 1, 2]:
                    self.triples.add(n)
                pending = []
        # A triple is already visible on its last receipt. Check this against
        # the group closure on each of the 27 measured credits.
        word = bytes.fromhex(word)
        seen = 0
        for i, b in enumerate(word):
            if b % 8 >= 3:
                seen += 1
                if seen <= 27:
                    last = sorted(v % 8 for v in word[max(i - 2, 0) : i + 1])
                    assert (last == [3, 4, 5]) == (seen in self.triples)
        assert n == len(marks) and marks == sorted(marks)
        assert 27 in self.close

    def triple(self, c):
        assert c in self.close
        return int(c in self.triples)

    def reply(self, c):
        return self.close.get(bisect_left(self.marks, c) + 1)


def books(held):
    path, digest, designs = (
        (SETUP["PATH"], HELD, SETUP["trials"]())
        if held
        else (LAB["TRAIN"], TRAIN, LAB["trials"](True))
    )
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    for (d, words, marks, repeat), expected in zip(
        json.loads(raw), designs, strict=True
    ):
        assert tuple(d) == expected
        level, rot, desc, _, q = d
        _, _, coords, _, _ = LAB["panel"](level, rot, False)
        local = dict(zip(coords, words, strict=True))
        if level == 5:
            assert repeat == [item[0] for item in marks]
        for stamp in (0, 1):
            assert len(bytes.fromhex(marks[stamp][0])) == 32
        a = Reader(local[LAB["A"]], marks[0][1][0])
        b = Reader(local[LAB["B"]], marks[0][1][1])
        c = Reader(local[LAB["C"]], marks[1][1][0])
        yield (level, rot, desc, bool(q & 16)), q % 16, (a, b, c)


def forecast(first, second):
    """No mask, preparation label, orientation, second reader or stamp."""
    x, y = second, first
    while True:
        x, y = 1 - y, x
        yield x, y, y * (1 - x)


def actual(a, b, t):
    return a.triple(t), b.triple(t), int(a.marks[t - 1] >= t)


def panel(runs):
    stats = Counter()
    for mask in MASKS + (0, 5, 10, 15):
        a, b, c = runs[mask]
        for start in range(3, 22, 3):
            predicted = forecast(a.triple(start), a.triple(start + 3))
            if mask in MASKS:
                stats["initial late"] += int(a.close[start + 3] > start + 3)
            ok = True
            for t, (x, y, g) in zip(range(start + 6, 28, 3), predicted):
                outcome = actual(a, b, t)
                hit = outcome == (x, y, g)
                ok &= hit
                if mask not in MASKS:
                    continue
                stats["all"] += 1
                stats["right"] += hit
                if start == 3:
                    stats["main"] += 1
                    stats["hit"] += hit
                    if y:
                        reply = c.reply(t)
                        stats[
                            "missing"
                            if reply is None
                            else "correct"
                            if reply == t + 6
                            else "wrong"
                        ] += 1
                        if reply is not None:
                            stats["blank same"] += int(runs[0][2].reply(t) == reply)
            if mask not in MASKS and start == 3:
                stats["controls fail"] += int(not ok)
        if mask in MASKS:
            for t in DATES:
                stats["ticks"] += c.triple(t)
                x, y, g = actual(a, b, t)
                stats["gate"] += int(g == y * (1 - x))
    # Independent uniform choice of one of four later marks.
    for mask in MASKS:
        a, b, _ = runs[mask]
        stats["one of four"] += int(
            sum(actual(a, b, t)[2] for t in (9, 12, 15, 18)) == 1
        )
    for k, t in enumerate(DATES):
        pairs = [
            [actual(*runs[m][:2], t) for m in group] for group in ((3, 12), (6, 9))
        ]
        # At t=3 mask 3 has (1,0) and mask 12 (0,1).
        stats["fringe"] += int(
            all(
                tuple(map(sum, zip(*pair))) == (1, 1, (1 + k + j) % 2)
                for j, pair in enumerate(pairs)
            )
        )
    return stats


def compare(held):
    panels = {}
    for key, mask, row in books(held):
        panels.setdefault(key, {})[mask] = row
    return {key: panel(runs) for key, runs in panels.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for held in (False, True):
        for key, stats in compare(held).items():
            print(key, dict(stats), flush=True)
