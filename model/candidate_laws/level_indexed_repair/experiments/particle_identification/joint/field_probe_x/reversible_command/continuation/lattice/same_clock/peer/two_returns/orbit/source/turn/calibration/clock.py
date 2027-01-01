"""What is single-valued on the records? See E. Mostaque, RelationalMethod 2–3."""

from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

WHEEL = run_path(str(Path(__file__).resolve().parents[1] / "wheel.py"))["wheel"]
OFFSETS = (0, 1, 2, 4, 6)
# Extra payments (F,H,S). Both second doors are allowed at either placement.
MENU = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 0, 1), (1, 1, 1))


def sample(strip):
    return tuple(strip[k] for k in OFFSETS)


def options(x, y, gap):
    """Possible second phases given the initial pair and H's count difference."""
    for f, h, s in MENU:
        n = gap - h
        yield ((x + n + s) % 8, (y + 2 * n + f) % 8), (n, f, h, s)


def triples(start, end):
    """Only complete triples between stable windows. Both answers modulo eight."""
    dx, dy = (b - a for a, b in zip(start, end, strict=True))
    return (dy - dx) % 8, (2 * dx - dy) % 8


class Reader:
    def __init__(self, sites, chart):
        p, h, d, s, x, f, y = sites
        slow = WHEEL(chart, p, s, x, 1)
        fast = WHEEL(chart, p, f, y, 2)
        self.totals = {}
        self.index = defaultdict(list)
        self.bits = {}
        self.miss = {}
        for a, b in product(range(8), repeat=2):
            self.totals[a, b] = tuple(
                1 + slow[(a + i) % 8][0] + fast[(b + 2 * i) % 8][0] for i in range(8)
            )
            self.index[sample(self.totals[a, b])].append((a, b))
            self.bits[b] = tuple(fast[(b + 2 * i) % 8][1] for i in range(4))
            (self.miss[b],) = (i for i in range(4) if not fast[(b + 2 * i) % 8][0])

    def phase(self, sizes, answer):
        """One selected yes/no question at F, tagged in this window only."""
        (x, y), (u, v) = self.index[sizes]
        assert u == x
        k = next(i for i in range(4) if self.bits[y][i] != self.bits[v][i])
        return (x, y) if answer(k) == self.bits[y][k] else (u, v)

    def infer(self, first, last, gap, answer):
        """All compatible answers, asking F only if ordinary spans differ."""
        starts = self.index[first]
        ends = self.index[last]

        def possible(phases):
            return {
                result
                for a, b in phases
                for finish, result in options(a, b, gap)
                if finish in ends
            }

        choices = possible(starts)
        if len(choices) > 1:
            assert {row[1:] for row in choices} == {(1, 0, 0), (1, 1, 1)}
            choices = possible([self.phase(first, answer)])
        if len(choices) != 1:
            raise ValueError("No unique span and command on this domain")
        return choices.pop()

    def extended(self, left, right, answer, from_fast):
        """Starts on H counts 41 and 81. Reject departures from the stable words."""
        if any(strip not in self.totals.values() for strip in (left, right)):
            return None
        first, last = sample(left), sample(right)
        n, f, h, s = self.infer(first, last, 40, answer)
        # The alternatives agree on the position of F's missed payment.
        (miss,) = {self.miss[b] for _, b in self.index[last]}
        q = next(q for q in range(58, 62) if (q - 81) % 4 == miss)
        lift = 8 * int(from_fast(q))
        return n - lift, f + lift, h + lift, s + lift

    def certify(self):
        """Enumerate the full stable class without the preparation correlations."""
        assert len(self.index) == 32
        for (x, y), (u, v) in self.index.values():
            even, odd = sorted((y, v), key=lambda n: n % 2)
            assert x == u and even % 2 == 0 and odd == (even + 5) % 8
            assert self.totals[x, y] == self.totals[u, v]
        assert (
            max(
                len({tuple(w[i] for i in ix) for w in self.totals.values()})
                for ix in combinations(range(8), 4)
            )
            == 26
        )
        records = defaultdict(set)
        for (x, y), strip in self.totals.items():
            first = sample(strip)
            assert self.phase(first, self.bits[y].__getitem__) == (x, y)
            for gap in range(16, 24):
                for end, row in options(x, y, gap):
                    last = sample(self.totals[end])
                    records[first, last, gap].add(row)
                    assert self.infer(first, last, gap, self.bits[y].__getitem__) == row
            for n, j in product(range(8), repeat=2):
                end = ((x + n + j) % 8, (y + 2 * n + j) % 8)
                assert triples((x, y), end) == (n, j)
        assert Counter(map(len, records.values())) == {1: 1792, 2: 256}
        for (_, _, gap), rows in records.items():
            if len(rows) > 1:
                assert rows == {(gap, 1, 0, 0), (gap - 1, 1, 1, 1)}
