"""Count cycles using only the thirteen interior journals on a line."""

from collections import defaultdict
from functools import lru_cache


def counter(strip):
    """Follow local order and internal tickets. Cut every other delivery edge."""
    incoming, sent, closes = {}, defaultdict(list), defaultdict(list)
    for u, (near, priority, raw) in strip.items():
        seen = defaultdict(int)
        credit = 0
        for pos, byte in enumerate(bytes.fromhex(raw), 1):
            label, side = divmod(byte, 8)
            if side < 3:
                sent[u, near[side]].append((pos, label))
            else:
                assert side < 6
                v = priority[side-3]
                if v in strip:
                    incoming[u, pos] = v, seen[v], label
                    seen[v] += 1
                credit += 1
                if credit % 3 == 0:
                    closes[u].append(pos)

    @lru_cache(None)
    def past(u, pos):
        if not pos:
            return frozenset()
        result = past(u, pos-1)
        if pos in closes[u]:
            result = result | {(u, pos)}
        if (u, pos) in incoming:
            v, ordinal, label = incoming[u, pos]
            issue, other = sent[v, u][ordinal]
            assert label == other
            result = result | past(v, issue)
        return result

    def count(start, stop):
        x, i = start
        y, j = stop
        first = x, closes[x][i-1]
        earlier = past(y, closes[y][j-1])
        if first not in earlier:
            return None
        return sum((u, b) in earlier and first in past(u, a)
                   for u, row in closes.items() for a, b in zip(row, row[1:]))

    return count
