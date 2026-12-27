"""Interventions at equal nominal arrival. Only the chart and own products enter."""

from ...janus_echo.reader import distances
from .. import search
from .reader import solve


def cone(near, h):
    d = distances(near, h)
    p = [int(i == h) for i in range(len(near))]
    for i in sorted(range(len(d)), key=d.__getitem__):
        p[i] ^= sum(p[j] for j in near[i] if d[j] < d[i]) % 2
    return d, p


def local(near, h, free, shots):
    """Cancel the suffix of each path, including contributions with even path count."""
    d, p = cone(near, h)
    limit = len(free)-4
    linear = [1 << h]
    for _ in range(limit+1):
        col = linear[-1]
        linear.append(sum(((col >> i & 1) ^ (sum(col >> j & 1 for j in contacts) % 2)) << i
                          for i, contacts in enumerate(near)))

    def tail(s, pulse):
        t = pulse + d[s] + 1
        return free[t] ^ shots[s, pulse][t] ^ (linear[d[s]+1] >> s & 1)

    known = {h: free[0] ^ free[1]}
    direct = known.copy()
    for i in sorted(range(len(d)), key=d.__getitem__):
        if not 1 <= d[i] <= limit:
            continue
        corrected = raw = tail(i, 2)
        for j in near[i]:
            if d[j] < d[i]:
                if j != h:
                    corrected ^= tail(j, 3)
                if p[j]:
                    raw ^= known[j]
                    corrected ^= known[j]
        if p[i]:
            known[i], direct[i] = corrected, raw
        elif corrected:
            raise ValueError("Nonzero residual at an even path count")
    return known, direct


def complete(near, left, right):
    """Return the common initial profile, or abstain on any remaining freedom."""
    if any(left[i] != right[i] for i in left.keys() & right.keys()):
        raise ValueError("Conflicting local records")
    rows = search.responses(near, 1)[0]
    x, remaining = solve([(rows[i], b) for i, b in (left | right).items()], len(rows))
    _, invisible = solve([(row, 0) for row in rows], len(rows))
    if remaining != invisible:
        return None
    return sum(((row & x).bit_count() % 2) << i for i, row in enumerate(rows))
