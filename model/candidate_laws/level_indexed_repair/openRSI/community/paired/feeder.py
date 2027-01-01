"""Separate a four-worker feeder from any trip on a 12-worker tree.

Only the nearest three feeder stations require hands in this calculation.
The most distant can send either zero or one payment on any service.
"""

from itertools import product
from collections import deque


def visit(orders):
    # 0 is core, 1..3 next three feeder nodes and 4 the funded tip.
    # Each nearest worker can have at most two incoming payments per service.
    # Its queue is fully discharged and only one payment can use each door.
    doors = [(i - 1, i + 1, -1)[::direction] for i, direction in enumerate(orders, 1)]

    def pay(i, h, m):
        assert 0 <= m <= 2
        return [doors[i - 1][(h + j) % 3] for j in range(m)]

    # Before service of 1,3. "age" is zero when the core is empty.
    queue = deque([(h, 0, t, 0) for t in (0, 1) for h in product(range(3), repeat=3)])
    seen = set()
    while queue:
        x = queue.popleft()
        if x in seen:
            continue
        seen.add(x)
        (u, v, w), a, c, age = x
        r = pay(1, u, a)
        s = pay(3, w, c)
        b = (2 in r) + (2 in s)
        q = pay(2, v, b)
        hands = ((u + a) % 3, (v + b) % 3, (w + c) % 3)
        fresh = 0 in r
        assert not fresh or not age
        for tip in (0, 1):
            na = int(1 in q)
            nc = tip + (3 in q)
            # Core silent, or the trip ends at another outlet.
            queue.append((hands, na, nc, 0))
            if fresh or age:
                # Trip ends by payment to 1.
                queue.append((hands, na + 1, nc, 0))
                # Trip may continue. Its final issue occurs by half-service 23.
                if age < 11:
                    queue.append((hands, na, nc, age + 1))
    return len(seen)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for d in product((-1, 1), repeat=3):
        n = visit(d)
        assert n in (270, 284, 292)
        print(d, n)
