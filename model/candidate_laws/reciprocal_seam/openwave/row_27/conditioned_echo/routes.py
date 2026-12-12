"""A first-arrival prediction from oriented loops, independent of the time stepper."""

from collections import defaultdict, deque
from fractions import Fraction as Q
from math import atan2, cos, degrees, hypot, pi, sin
from pathlib import Path

from ...row_26.operational_coarea.consensus_code.instrument import require
from ...row_29.forced_step.forced_step import sphere_chart

HERE = Path(__file__).resolve().parent
CENTER = 59
PEERS = (57, 58, 56)
# Fixed loop hardware in cyclic order. The identifiers are the calibration
# addresses on mask 0. Other masks are addressed by signed edges only.
RINGS = {
    5: (5, 7, 6, 20, 23, 21),
    6: (6, 9, 37, 78, 20),
    8: (10, 13, 33, 74, 36),
    12: (22, 76, 58, 41, 61),
    16: (33, 35, 34, 73, 75, 74),
    18: (36, 74, 75, 72, 54, 57, 77, 38, 39),
    22: (41, 43, 42, 60, 63, 61),
    24: (48, 52, 55, 53, 50, 51),
}
HANDS = {
    5: (20, 23),
    6: (20, 23),
    8: (33, 35),
    12: (61, 63),
    16: (33, 35),
    22: (61, 63),
    24: (53, 50),
}
PAIRS = ((22, 16), (22, 8), (12, 16), (5, 24), (6, 24), (6, 16))


def edges(r):
    loop = RINGS[r]
    return tuple(zip(loop, loop[1:] + loop[:1], strict=True))


def oriented(r):
    return tuple(
        sorted((min(a, b), max(a, b), 1 if a < b else -1) for a, b in edges(r))
    )


def bearing(weights):
    """A first circular moment, under a separate equal-sector convention."""
    angle = [2 * pi * i / len(weights) for i in range(len(weights))]
    norm = sum(weights)
    x = sum(cos(a) * float(p / norm) for a, p in zip(angle, weights, strict=True))
    y = sum(sin(a) * float(p / norm) for a, p in zip(angle, weights, strict=True))
    require(hypot(x, y) > 0.1, "No stable axis")
    return dict(
        degrees=round(degrees(atan2(y, x)), 6), concentration=round(hypot(x, y), 7)
    )


class Chart:
    def __init__(self, w):
        ch = sphere_chart("Level 1", "optical", w["peers"], w["back"], w["enrolled"])
        self.chart = ch
        faces = {
            tuple(sorted((*ch.seams[i], s) for i, s in row.items())): j
            for j, row in enumerate(ch.curl)
        }
        self.ids = {r: faces[oriented(r)] for r in RINGS}
        self.pairs = {}
        self.central = set()
        for i, layers in enumerate(ch.sides):
            (a, s), (b, t) = layers
            require(
                s == -t and ch.areas[a] > 0 and ch.areas[b] > 0, "Wrong cell incidences"
            )
            if CENTER in ch.seams[i]:
                self.central.update((a, b))
            if a != b:
                self.pairs[i] = (a, b)
        require(len(self.central) == 2, "Missing central aperture")

    def travel(self, source, target):
        """Sum the path amplitudes from the preceding distance layer."""
        ch = self.chart
        a, b = self.ids[source], self.ids[target]
        neighbours = defaultdict(list)
        for j, k in self.pairs.values():
            neighbours[j].append(k)
            neighbours[k].append(j)
        n = {a: 0}
        q = deque([a])
        while q:
            u = q.popleft()
            for v in neighbours[u]:
                if v not in n:
                    n[v] = n[u] + 1
                    q.append(v)
        require(len(n) == ch.faces, "Disconnected calibration")
        p = {a: Q(1)}
        count = {a: 1}
        bypass = {a: int(a not in self.central)}
        for u in sorted(n, key=n.get):
            if u == a:
                continue
            prior = [j for j in neighbours[u] if n[j] == n[u] - 1]
            count[u] = sum(count[j] for j in prior)
            bypass[u] = sum(bypass[j] for j in prior) if u not in self.central else 0
            p[u] = sum(p[j] for j in prior) / (9 * ch.areas[u])
            require(p[u] > 0, "Missing path")
        rim = []
        for x, y in edges(target):
            i = ch.index[min(x, y), max(x, y)]
            u, v = self.pairs[i]
            z = u if v == b else v
            require(b in (u, v), "Wrong rim")
            rim.append(p[z] if n[z] == n[b] - 1 else Q(0))
        mark = sum(rim) / (3 * ch.areas[b])
        require(mark == 3 * p[b], "Path and detector mismatch")
        return dict(
            source=source,
            target=target,
            first=n[b],
            magnetic=str(mark),
            rim=list(map(str, rim)),
            routes=count[b],
            avoiding_aperture=bypass[b],
            **bearing(rim),
        )
