"""Audit which local dates the static chart and the calibration inequalities force."""

from collections import defaultdict
from pathlib import Path
import runpy

R = runpy.run_path(str(Path(__file__).with_name("ring.py")))


def fixed(points, full):
    """Tight lower bounds propagate along arrows. Tight upper bounds run backwards."""
    sq, links, across, _ = R["network"](points)
    graph, reverse = defaultdict(set), defaultdict(set)

    def add(a, b):
        graph[a].add(b)
        reverse[b].add(a)

    for (u, v), s in sq.items():
        if s == 1 and (full or v in links[u]):
            for i in range(14):
                add((u, i), (v, i+1))
    for u, v in across:
        for i in range(8):
            add((v, i+7), (u, i))

    def reach(edges):
        first = next(u for u, p in points.items() if p == (4, 0))
        pending = [(first, 7)]
        seen = set(pending)
        for a in pending:
            for b in edges[a]-seen:
                seen.add(b)
                pending.append(b)
        return seen

    return reach(graph) & reach(reverse)


def audit(points):
    results = []
    for full in (False, True):
        forced = fixed(points, full)
        expected = set()
        for u, p in points.items():
            n = 4-R["height"](p)
            if n and not full:
                n = R["margin"](p)
            expected.update((u, i) for i in range(n, 15-n))
        assert forced == expected
        results.append(len(forced))
    return tuple(results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key in ("4", "3", "reverse", "202"):
        print(key, audit(R["labels"](R["source"](key))))
