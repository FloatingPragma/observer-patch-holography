"""What the complete-sphere contact equations fix before release."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path


SOURCE = Path(__file__).resolve().parents[4] / "free_response" / "composite"
levels = run_path(str(SOURCE / "levels.py"))
prices = run_path(str(SOURCE / "prices.py"))


@cache
def profile():
    doors = levels["geometry"](4)
    vectors, size = prices["kernel"](doors)
    assert size == len(doors) - prices["rank"](doors) == 1
    assert vectors[6][0] != 0
    q = {v: (row[0] * vectors[6][0]) % 3 for v, row in vectors.items()}
    assert q[6] == 1
    assert all(sum(q.get(i, 0) for i in near) % 3 == 0 for near in doors.values())
    return q, doors


def meter(even, odd):
    q, _ = profile()
    return {2*v + lane: factor * price % 3
            for v, price in q.items() for lane, factor in enumerate((even, odd))}


def census():
    """For every pair of gates around each collector, find the opposite junction."""
    q, doors = profile()
    by_drain = {}
    for i, row in doors.items():
        for v in row:
            if v not in doors:
                by_drain.setdefault(v, []).append(i)
    assert len(by_drain) == 20
    counts = Counter()
    for drain, gates in by_drain.items():
        assert len(gates) == 3
        for g, h in zip(gates, gates[1:] + gates[:1], strict=True):
            matches = []
            for x in set(doors[g]) - {drain}:
                for y in set(doors[h]) - {drain}:
                    for v in set(doors[x]).intersection(doors[y]):
                        w, = set(doors[v]) - {x, y}
                        matches.append((x, y, w))
            (x, y, w), = matches
            values = {q[x], q[y], q[w]}
            counts[next(iter(values)) if len(values) == 1 else "mixed"] += 1
    return counts
