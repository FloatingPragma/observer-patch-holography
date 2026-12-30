"""Strict causal witnesses for observed transactions, in units of T/48."""
from functools import cache
from collections import Counter


def dates(paths, readers, chart, measured, n, fraction, bits):
    # One unit here is a twelfth of a nominal passage. Offsets preserve
    # distinct receipts, including several in one intake.
    result = {}
    for i, (path, visits) in enumerate(zip(paths, measured, strict=True)):
        for k, terms in enumerate(visits, 1 if i == 0 else 2):
            time = 48*(k-1)
            for j, (u, v, shift) in enumerate(path):
                if j:
                    time += 12*terms[j-1][0]
                value = time + chart[v][1].index(u)
                assert result.setdefault((u, v, k+shift), value) == value
            assert time == 48*(k-1) + (48 if i == 0 else 12)
    for u, _, p, s in readers:
        for k in range(1, n+1):
            start = 48*(k-1)+12+chart[u][1].index(p)
            assert result.setdefault((p, u, k), start) == start
            assert (s, u, k) not in result
            delta = fraction[bits[u][k-1]]
            result[u, s, k] = start+delta-10
            result[s, u, k] = start+delta
            if k < n:
                date = 48*k + chart[p][1].index(u)
                assert result.setdefault((u, p, k+1), date) == date
    return result


def compare_books(chart, books, cases):
    # Record to record. Each issued payment precedes its receipt, but
    # different contacts need not deliver in the order of the issues.
    receivers = {}
    issues = {}
    for u, word in books.items():
        doors, priority = chart[u]
        count = Counter()
        # The reachability walk below fails if any needed ancestor is missing.
        for j, a in enumerate(word[:96]):
            k = a % 8
            if k < 3:
                e = (u, doors[k])
                table = issues
            else:
                e = (priority[k-3], u)
                table = receivers
            count[e] += 1
            table[(*e, count[e])] = j

    fixed = {(v, receivers[p, v, k]): [d[p, v, k] for d in cases] for p, v, k in cases[0]}
    source = {(q, i): (p, issues.get((p, q, k))) for (p, q, k), i in receivers.items() if p in books}

    @cache
    def reach(u, j):
        if j < 0:
            return [float("-inf")]*len(cases)
        prev = reach(u, j-1)
        if (u, j) in source:
            p, i = source[u, j]
            assert i is not None
            prev = list(map(max, prev, reach(p, i)))
        if (u, j) in fixed:
            current = fixed[u, j]
            assert all(a < b for a, b in zip(prev, current)), (u, j, prev, current)
            return current
        return prev

    for u, j in fixed:
        reach(u, j)
    reach.cache_clear()
