"""Exact dates for finite credit reports and tests of transfer across readers."""
from bisect import bisect_right
from collections import deque


def first(marks, n):
    """First receipt reporting at least j, with one past the end for absence."""
    result = [0]
    for k, j in enumerate(marks, 1):
        assert len(result) - 1 <= j <= n
        result.extend([k] * (j + 1 - len(result)))
    result.extend([len(marks) + 1] * (n + 2 - len(result)))
    return result


def spans(a, b):
    """At peer receipt j, credit p of the centre is known. Credit q learns j."""
    back = first(a, len(b))
    assert all(x <= y for x, y in zip([0] + b, b))
    return [(p, back[j], j) for j, p in enumerate(b, 1)]


def centre_dates(returns):
    """Build unit intervals by ordering the fractional parts of the dates."""
    m = len(returns) - 2
    level = [-1] * (m + 1)
    edges = [[] for _ in range(m + 1)]
    degree = [0] * (m + 1)

    def before(u, v):
        edges[u].append(v)
        degree[v] += 1

    p = 0
    for k in range(1, m + 1):
        while returns[p + 1] <= k:
            p += 1
        assert p < k
        level[k] = max(level[k - 1], 1 + level[p])
        if level[k] == level[k - 1]:
            before(k - 1, k)
        if p and level[k] == level[p] + 1:
            before(p, k)
        if level[k] == level[p + 1] + 1:
            before(k, p + 1)

    queue = deque(i for i in range(1, m + 1) if not degree[i])
    unit = m + 1
    dates = [-unit] * (m + 1)
    assigned = 0
    while queue:
        i = queue.popleft()
        assigned += 1
        dates[i] = level[i] * unit + assigned
        for j in edges[i]:
            degree[j] -= 1
            if not degree[j]:
                queue.append(j)
    assert assigned == m
    for i in range(1, m + 1):
        t = returns[i]
        assert dates[t - 1] < dates[i] + unit
        assert t > m or dates[i] + unit < dates[t]
    return dates[1:], unit


def complete(a, b, x, r):
    """Insert peer dates into open windows and check all reports by threshold."""
    m, n = len(a), len(b)
    assert len(x) == m and r > 0
    assert all(s < t for s, t in zip(x, x[1:]))
    start = x[0] - 1 if x else 0
    shifted = []
    for p, q, j in spans(a, b):
        low = max(x[q - 2] if q > 1 else start, x[p - 1] + r if p else start)
        assert q > m or low < x[q - 1]
        assert p == m or low < x[p] + r
        # The lower endpoints never decrease. Put j/(n+1) above them.
        shifted.append(low * (n + 1) + j)
    # Equal half delays choose the peer origin. Scale both books to integers.
    delay = r * (n + 1)
    centre = [2 * t * (n + 1) for t in x]
    peer = [2 * t - delay for t in shifted]
    assert all(s < t for s, t in zip(peer, peer[1:]))
    assert [bisect_right(peer, t - delay) for t in centre] == a
    assert [bisect_right(centre, t - delay) for t in peer] == b
    return centre, peer, delay


def fit(a, b):
    outward = first(b, len(a))
    back = first(a, len(b))
    returns = [back[j] for j in outward]
    assert all(i < returns[i] for i in range(1, len(a) + 1))
    return complete(a, b, *centre_dates(returns))


def enclosure(outer, inner):
    """Find a missed interval containing a reported return on another arm."""
    starts = [p for p, _, _ in inner]
    for p, q, j in outer:
        k = bisect_right(starts, p)
        if k < len(inner):
            u, v, t = inner[k]
            if v < q:
                assert p < u < v < q
                return (p, q, j), (u, v, t)
    return None
