"""Compose ordered transfers on paired books. No simulation or service index."""

from bisect import bisect_left
from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
READER = runpy.run_path(str(HERE / "read.py"))
FORECAST = {
    "blank": ((8, 12, 20, 20), (6, 12, 18, 18), (6, 10, 16, 16)),
    "forward": ((6, 12, 18, 18), (8, 12, 20, 18), (6, 10, 18, 16)),
    "backward": ((6, 12, 18, 18), (6, 12, 18, 18), (9, 11, 17, 21)),
}
CLOCKS = {"blank": ["111"], "forward": ["000"], "backward": ["000", "111"]}


def load():
    pairs = json.loads(gzip.decompress((HERE / "inside.json.gz").read_bytes()))
    for row, inside in zip(READER["load"](), pairs, strict=True):
        assert all(row[k] == inside[k] for k in ("level", "seed", "phase", "reverse"))
        assert row["sites"][:6] == inside["sites"]
        yield row, inside["arms"]


def mark(i, phase=0, lap=0):
    return 3 + i//2 + phase + 3*lap


class Circuit:
    def __init__(self, row, arm, reports):
        pages = READER["groups"](row, row["arms"][arm])
        self.dates = [[d for d, _, _ in g] for g in pages[:6]]
        self.reports = reports
        assert len(reports) == 6
        for pair in reports:
            assert len(pair) == 2
            for line in pair:
                assert len(line) == 48 and line == sorted(line) and line[0] >= 0

    def route(self, i, start, direction, length):
        """Earliest report, then the first issue group after that receipt."""
        for _ in range(length):
            date = self.dates[i][start]
            line = self.reports[i][int(direction < 0)]
            k = bisect_left(line, date)
            assert date > 0 and k < len(line)
            i = (i + direction) % 6
            start = bisect_left(self.dates[i], k + 1)
            assert start < len(self.dates[i])
        return start

    def compare(self, i, start):
        f = self.route(i, start, 1, 6)
        g = self.route(i, start, -1, 6)
        ends = f, g, self.route(i, g, 1, 6), self.route(i, f, -1, 6)
        return tuple(self.dates[i][end] - self.dates[i][start] for end in ends)

    def transfer(self, i, phase, direction):
        j = (i + direction*2) % 6
        d = self.dates[i]
        a = mark(i, phase)
        b = self.route(i, a, direction, 2)
        b1 = self.route(i, a+3, direction, 2)
        if b1 != b+3 or d[a+3] != d[a]+6 or self.dates[j][b1] != self.dates[j][b]+6:
            return None
        return divmod(b - mark(j), 3)

    def clocks(self):
        links = {(i, p, s): self.transfer(i, p, s)
                 for i in (0, 2, 4) for p in range(3) for s in (-1, 1)}
        for phases in product(range(3), repeat=3):
            edges = {}
            for k, phase in enumerate(phases):
                for s in (-1, 1):
                    nxt = (k+s) % 3
                    step = links[2*k, phase, s]
                    if step is not None and step[1] == phases[nxt]:
                        edges[k, nxt] = step[0]
            if len(edges) == 6:
                yield "".join(map(str, phases)), edges


def score(row, pairs, arm):
    c = Circuit(row, arm, pairs[arm])
    trials = [c.compare(i, mark(i, p, lap))
              for lap in range(2) for i in (0, 2, 4) for p in range(3)]
    clocks = dict(c.clocks())
    return trials, clocks


if __name__ == "__main__":
    data = list(load())
    for arm in data[0][1]:
        readings = [score(row, pairs, arm) for row, pairs in data]
        print(arm, "clock choices", Counter(tuple(choices) for _, choices in readings))
        if arm in FORECAST:
            print("misses", Counter(sum(x != FORECAST[arm][j % 3]
                                       for j, x in enumerate(trials))
                                    for trials, _ in readings))
            print(readings[0][1])
