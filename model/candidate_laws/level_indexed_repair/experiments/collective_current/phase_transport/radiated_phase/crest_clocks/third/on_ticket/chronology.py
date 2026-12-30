"""Affine pilot tests on the partial order of the enrolled signed books."""

from collections import deque
from fractions import Fraction as Q
from itertools import product

F, R = 62737, 62742


def precedences(words, clock, extra=None):
    """Keep only the latest predecessor on each clock. No common start required."""
    extra = extra or {}
    prev, ticks = {}, {}
    for u, w in words.items():
        n = 0
        for i, d in enumerate(w):
            prev[u, i] = [((u, i - 1), 0)] if i else []
            if u in clock and d == -clock[u]:
                n += 1
                ticks[u, i] = (u, n)
    for u, w in words.items():
        for v in set(w).intersection(words):
            out = [i for i, d in enumerate(w) if d == v]
            back = [i for i, d in enumerate(words[v]) if d == -u]
            for a, b in zip(out, back, strict=True):
                prev[v, b].append(((u, a), int(not extra and {u, v} == {F, R})))
    pending = deque()
    after = {}
    degree = {}
    for e, p in prev.items():
        degree[e] = len(p)
        if not p:
            pending.append(e)
        for a, n in p:
            after.setdefault(a, []).append(e)
    paths = {}
    bounds = set()
    slack = None
    while pending:
        e = pending.popleft()
        # Latest F and R ancestors. The third component independently checks
        # one fixed affine solution in units of 1/8 tick with a 1/8 crossing floor unless specific events are pinned.
        f = r = 0
        t = None
        for a, n in prev[e]:
            x, y, z = paths[a]
            f, r = max(f, x), max(r, y)
            if z is not None:
                t = z + n if t is None else max(t, z + n)
        if e in ticks:
            u, i = ticks[e]
            if u == F:
                if r:
                    bounds.add((R, r, i))
                f = i
            else:
                if f:
                    bounds.add((F, f, i))
                r = i
            date = 8 * i + 4 * (u == R)
            assert e not in extra or extra[e] == date
        elif e in extra:
            date = extra[e]
        else:
            date = None
        if date is not None:
            if t is not None:
                gap = date - t
                slack = gap if slack is None else min(slack, gap)
            t = date
        paths[e] = f, r, t
        for v in after.get(e, ()):
            degree[v] -= 1
            if not degree[v]:
                pending.append(v)
    assert len(paths) == len(prev) and extra.keys() <= paths.keys()
    return bounds, slack


def interval(conditions):
    """Project out the common offset b with F(i)=i and R(j)=b+j*t."""
    forward = [(i, j) for u, i, j in conditions if u == F]
    backward = [(i, j) for u, i, j in conditions if u == R]
    lower = Q(0)
    upper = None
    for (i, j), (k, end) in product(forward, backward):
        # i-j*t < b < end-k*t.
        if j > k:
            if (i - end) * lower.denominator > lower.numerator * (j - k):
                lower = Q(i - end, j - k)
        elif j < k:
            if upper is None or (end - i) * upper.denominator < upper.numerator * (
                k - j
            ):
                upper = Q(end - i, k - j)
        elif i >= end:
            return None
    assert upper is not None
    if lower >= upper:
        return None
    return lower, upper
