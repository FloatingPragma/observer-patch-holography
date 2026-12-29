"""Recover the relative history one contact beyond a visible set."""

from .. import search
from .reader import solve

DIRECT = (((2, 18), (7, 10)), ((20, 37, 62, 74), (42, 46, 48, 64)))
OWN = (((7, 12, 13, 14, 15, 18), (0, 1, 3, 5, 10, 16)),
       ((41, 42, 46, 61, 62, 69, 70, 71, 74, 76, 78, 79),
        (2, 4, 6, 8, 10, 11, 13, 16, 17, 19, 52, 54)))


def catch(up, other, t):
    """Apply the contact correction from the three preceding relative products."""
    def delta(j):
        return up[j] ^ other[j] if j >= 0 else 0
    return (delta(t-1) != delta(t-2) and delta(t-2) != delta(t-3))


def expand(near, histories):
    """All visible histories begin with zero. Unknown products enter one by one."""
    known = dict(histories)
    while len(known) < len(near):
        extra = {}
        for h, data in known.items():
            missing = set(near[h]) - known.keys()
            if len(missing) != 1:
                continue
            j, = missing
            peers = [known[i] for i in near[h] if i != j]
            stop = min(len(data)-1, *(len(row) for row in peers))
            if stop < 2:
                continue
            new = [0]
            for t in range(1, stop):
                v = data[t+1] ^ data[t-1] ^ data[1] ^ data[t]
                for other in peers:
                    v ^= other[t] ^ catch(data, other, t)
                new.append(v ^ catch(data, new, t))
            old = extra.get(j, [])
            n = min(len(new), len(old))
            if new[:n] != old[:n]:
                raise ValueError("Incompatible extensions")
            extra[j] = max((new, old), key=len)
        if not extra:
            raise ValueError("Insufficient measured histories for this extension")
        known.update(extra)
    return sum(row[1] << i for i, row in known.items())


def ambiguity(near, group):
    """Least positive kernel vector zero on the visible stars, then one lift."""
    rows = search.responses(near, 1)[0]
    watch = {i for h in group for i in (h, *near[h])}
    zeros = [(r, 0) for r in rows] + [(1 << i, 0) for i in sorted(watch)]
    for j in reversed(range(len(rows))):
        trial = zeros + [(1 << j, 0)]
        if solve(trial, len(rows))[1]:
            zeros = trial
            continue
        k, _ = solve(zeros + [(1 << j, 1)], len(rows))
        x, _ = solve([(v, k >> i & 1) for i, v in enumerate(rows)], len(rows))
        return x, k
    raise AssertionError("Missing second preparation")
