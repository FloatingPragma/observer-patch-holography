"""A pooled reading from two local door settings per participating worker."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from math import lcm


def solve(graph, prices):
    """Solve (3I-A)h = 3c on a grounded chart by sparse elimination."""
    rows = {}
    for u, neighbours in graph.items():
        row = {u: Fraction(3)}
        if len(neighbours) != 3 or len(set(neighbours)) != 3 or u in neighbours:
            raise ValueError("Expected three different contacts")
        for v in neighbours:
            if v in graph:
                if u not in graph[v]:
                    raise ValueError("One-sided contact")
                row[v] = Fraction(-1)
        rows[u] = row
    rhs = {u: Fraction(3 * prices[u]) for u in rows}
    for u, row in rows.items():
        if row[u] <= 0:
            raise ValueError("An exterior contact is needed in each component")
        for v in row:
            if v == u:
                continue
            ratio = rows[v].pop(u) / row[u]
            rhs[v] -= ratio * rhs[u]
            for w, a in row.items():
                if w != u:
                    rows[v][w] = rows[v].get(w, 0) - ratio * a
    h = {}
    for u in reversed(rows):
        pivot = rows[u].pop(u)
        h[u] = (rhs[u] - sum(a * h[v] for v, a in rows[u].items())) / pivot
    return h


class Meter:
    """Integer sums. None represents any first exit from the panel."""

    def __init__(self, graph, reader=None):
        prices = {u: int(reader is None or u == reader) for u in graph}
        if reader is not None and reader not in graph:
            raise ValueError("Missing reader")
        h = solve(graph, prices)
        self.scale = d = lcm(*(x.denominator for x in h.values()))
        self.h = {u: int(x * d) for u, x in h.items()}
        self.h[None] = 0
        self.settings = {}
        for u, neighbours in graph.items():
            a, b, c = (self.h[u] - self.h.get(v, 0) - d * prices[u] for v in neighbours)
            if a + b + c:
                raise ValueError("The chart fails the integer check")
            self.settings[u] = (a, a + b, 0)

    def reading(self, panel):
        """Unlisted stations have made no payment since the common start."""
        total = 0
        for u, (first, last) in panel.items():
            if first not in (0, 1, 2) or last not in (0, 1, 2):
                raise ValueError("Bad door")
            p = self.settings[u]
            total += p[last] - p[first - 1]
        return total

    def pair_count(self):
        return len({(a+b) % self.scale
                    for a, b in combinations_with_replacement(self.h.values(), 2)})

    def register(self):
        moves = defaultdict(list)
        moves[0].append((None, None))
        for x, a in self.h.items():
            for y, b in self.h.items():
                if x != y:
                    moves[(a - b) % self.scale].append((x, y))
        return dict(moves)

    def cost(self, delta, x, y):
        value, rem = divmod(self.h[x] - self.h[y] - delta, self.scale)
        if rem:
            raise ValueError("Nonintegral cost")
        return value

    def locate(self, delta, moves):
        """Two snapshots in argument order, with unknown chronological order."""
        options = moves.get(delta % self.scale, ())
        if len(options) != 1:
            raise ValueError("No unique displacement")
        x, y = options[0]
        return x, y, self.cost(delta, x, y)


class Grid:
    """Fixed point settings and a certified separation for the unit meter."""

    def __init__(self, meter, bits):
        self.d = 1 << bits
        self.settings = {u: tuple((2 * self.d * x + meter.scale) // (2 * meter.scale)
                                  for x in row) for u, row in meter.settings.items()}
        self.n = len(self.settings)
        self.meter = meter

    reading = Meter.reading

    def calibrate(self):
        moves = self.meter.register()
        self.keys = sorted(moves)
        self.moves = moves
        gaps = [b-a for a, b in zip(self.keys, self.keys[1:] + [self.meter.scale])]
        if any(len(v) != 1 for v in moves.values()):
            raise ValueError("Two displacements coincide")
        if min(gaps) * self.d <= 2 * self.n * self.meter.scale:
            raise ValueError("Insufficient separation")

    def locate(self, delta):
        """Unwrap to the nearest allowed displacement, including wrap at zero."""
        scale = self.meter.scale
        mod = scale * self.d
        value = (delta * scale) % mod
        i = bisect_left(self.keys, (value + self.d - 1) // self.d)
        matches = []
        for k in (self.keys[i-1], self.keys[i % len(self.keys)]):
            error = (k*self.d - value + mod//2) % mod - mod//2
            if abs(error) <= self.n * scale:
                exact, rem = divmod(delta * scale + error, self.d)
                if rem:
                    raise ValueError("Invalid phase")
                matches.append(self.meter.locate(exact, self.moves))
        if len(matches) != 1:
            raise ValueError("Bad reading")
        return matches[0]

    def cost(self, delta, x, y):
        """Use a known displacement. The error is at most n/d issues."""
        if 2 * self.n >= self.d:
            raise ValueError("Rounding could lose a payment")
        m = self.meter
        denom = self.d * m.scale
        num = self.d * (m.h[x] - m.h[y]) - delta * m.scale
        return (2*num + denom) // (2*denom)

    def closed(self, delta):
        if 2 * self.n >= self.d:
            raise ValueError("Rounding could lose a payment")
        return (self.d//2 - delta) // self.d
