"""Exhaust the grounded ternary stock readings on the complete Level 5 graph."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE.parents[1] / "levels.py"))
door = GEOMETRY["door"]
drains = GEOMETRY["drains"]


def eliminate(equations):
    """Rows over F3 as two bitsets, based at their first nonzero column."""
    pivots = {}
    for cols in equations:
        lead = min(cols)
        ones = sum(1 << (i - lead) for i in cols)
        twos = 0
        while ones | twos:
            if twos & 1:
                ones, twos = twos, ones
            assert ones & 1
            if lead not in pivots:
                pivots[lead] = (ones, twos)
                break
            # Cancel this coefficient. Equal nonzero coefficients subtract to
            # zero, and 2 - 1 = 1 while 1 - 2 = 2 in F3.
            p, n = pivots[lead]
            empty, unused = ~(ones | twos), ~(p | n)
            ones, twos = (
                (ones & unused) | (n & empty) | (twos & p),
                (twos & unused) | (p & empty) | (ones & n),
            )
            bits = ones | twos
            if bits:
                shift = (bits & -bits).bit_length() - 1
                assert shift
                lead += shift
                ones >>= shift
                twos >>= shift
    return pivots


def weights():
    homes = [h for h in range(20 * 4**5) if not drains(5, 2 * h)]
    working = set(homes)
    neighbours = {}
    for h in homes:
        row = [door(5, 2 * h, k)[0] // 2 for k in range(3)]
        neighbours[h] = [v for v in row if v in working]
    # Numbering in distance order keeps the local equations sparse in elimination.
    order = [0]
    seen = {0}
    queue = deque([0])
    while queue:
        for v in neighbours[queue.popleft()]:
            if v not in seen:
                queue.append(v)
                order.append(v)
                seen.add(v)
    assert seen == working
    index = {h: i for i, h in enumerate(order)}
    rows = eliminate([index[v] for v in neighbours[h]] for h in order)
    free = set(range(len(order))) - rows.keys()
    assert len(order) == 20400 and len(rows) == 20399 and len(free) == 1
    one, two = 1 << free.pop(), 0
    for i, (plus, minus) in sorted(rows.items(), reverse=True):
        pos, neg = one >> i, two >> i
        dot = (pos & plus).bit_count() + (neg & minus).bit_count()
        dot -= (pos & minus).bit_count() + (neg & plus).bit_count()
        if -dot % 3 == 1:
            one |= 1 << i
        elif -dot % 3 == 2:
            two |= 1 << i

    def solution(i):
        return ((one >> i) & 1) + 2 * ((two >> i) & 1)

    orient = solution(index[0])
    assert orient in (1, 2)
    q = {h: solution(i) * orient % 3 for i, h in enumerate(order)}
    assert sum(v != 0 for v in q.values()) == 13517 and q[0] == 1
    assert all(sum(q[v] for v in neighbours[h]) % 3 == 0 for h in homes)
    return q


def donors(q):
    return {
        "original": 0,
        "same": 2 * min(h for h in q if h and q[h] == 1),
        "opposite": 2 * min(h for h in q if q[h] == 2),
        "zero": 2 * min(h for h in q if q[h] == 0),
        "mirror": 1,
    }


if __name__ == "__main__":
    q = weights()
    print("Grounded home dimension 1, support 13,517, q(0) = 1;", donors(q))
