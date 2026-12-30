"""Check the geometric bound by searching from every home, without bearings or fields."""

from collections import Counter, deque
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from screen import Screen


def count(level, r):
    """Undrained screen. r counts contacts, not time or distance."""
    if not 1 <= r or 3 * r >= 2**level:
        raise ValueError("outside the local theorem")
    return 60 * ((r - 1) ** 2 // 4)


def first_overlap(near, start, cutoff):
    # At exactly k hops a flight from lane zero reaches lane k mod 2.
    # A home reached with both parities gives the required common register.
    seen = [{start}, set()]
    front = {start}
    for r in range(1, cutoff + 1):
        fresh = {v for u in front for v in near[u]} - seen[r % 2]
        if fresh & seen[1 - r % 2]:
            return r
        seen[r % 2].update(fresh)
        front = fresh
    return cutoff + 1


def check(level):
    screen = Screen(level)
    near = screen.across.tolist()
    seeds = [i for i, row in enumerate(screen.homes.tolist()) if min(row) < 12]
    distance = {i: 0 for i in seeds}
    assert len(distance) == 60
    queue = deque(seeds)
    while queue:
        u = queue.popleft()
        for v in near[u]:
            if v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)
    limit = (2**level - 1) // 3
    counts = Counter()
    for u in range(len(near)):
        hit = first_overlap(near, u, limit)
        assert hit == min(limit + 1, distance[u] + 3)
        counts[hit] += 1
    for r in range(1, limit + 1):
        assert sum(counts[i] for i in range(1, r + 1)) == count(level, r)
    return len(near), limit, count(level, limit)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for level in range(2, 6):
        print(level, *check(level))
    print(202, count(202, 13952), "of", 20 * 4**202)
