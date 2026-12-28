"""Integer certificates for local clocks. No coordinates or common time axis."""

from collections import Counter, defaultdict

# caller, peer, positive trial, negative trial. Each direction cancels once.
CYCLE = (
    (312, 444, 16, 18), (312, 724, 12, 10),
    (444, 312, 16, 15), (444, 724, 9, 10),
    (724, 312, 10, 11), (724, 444, 10, 9),
)

# Caller, enclosing trip, disjoint trips inside it. Each trip is (peer, rank).
NESTS = (
    (312, (564, 7), [(444, 12), (444, 13), (724, 7)]),
    (724, (312, 4), [(564, 6), (564, 7), (564, 8), (564, 9)]),
    (724, (564, 20), [(312, 13), (312, 14)]),
)


def cancellation(calls, axis):
    # Return - launch - reply + first reception. Collect the coefficient
    # of each *local* date after taking the signed differences.
    terms = defaultdict(Counter)
    for h, k, plus, minus in CYCLE:
        for index, sign in ((plus, 1), (minus, -1)):
            a, b, c, d = calls[h, k][index - 1]
            assert a[0] == d[0] == h and b[0] == c[0] == k
            for event, factor in ((a, -1), (b, 1), (c, -1), (d, 1)):
                terms[event[0]][event[axis]] += sign * factor
    result = {}
    for h, weights in terms.items():
        dates = sorted((t, n) for t, n in weights.items() if n)
        assert [n for _, n in dates] == [-1, 1] * (len(dates) // 2)
        assert dates
        result[h] = [[a, b] for (a, _), (b, _) in zip(dates[::2], dates[1::2])]
    return result


def nesting(calls, axis):
    def span(h, pair):
        k, rank = pair
        a, _, _, d = calls[h, k][rank - 1]
        return [a[axis], d[axis]]

    out = []
    for h, outer, inner in NESTS:
        left, right = span(h, outer)
        sub = [span(h, trip) for trip in inner]
        assert sub[0][0] == left and sub[-1][1] == right
        assert all(a < b for a, b in sub)
        assert all(a[1] < b[0] for a, b in zip(sub, sub[1:]))
        out.append([h, [left, right], sub])
    return out


def weak_dates(calls, axis, h, r):
    # Construct weakly increasing dates at the two ends of the r interval.
    # An edge (i,j,w) requires date[j] >= date[i] + w.
    edges = []
    for (caller, k), trips in calls.items():
        if caller != h:
            continue
        long = 724 in (h, k) and 564 not in (h, k)
        low, high = (r, 4) if long else (1, 2 + r)
        for a, _, _, d in trips:
            i, j = a[axis], d[axis]
            edges.extend([(i, j, low), (j, i, -high)])
    dates = sorted({i for i, _, _ in edges})
    edges.extend((i, j, 0) for i, j in zip(dates, dates[1:]))
    clock = dict.fromkeys(dates, 0)
    for _ in dates:
        for i, j, w in edges:
            clock[j] = max(clock[j], clock[i] + w)
    assert all(clock[j] - clock[i] >= w for i, j, w in edges)
    return clock


def check(calls):
    result = {"complete": {f"{h}/{k}": len(v) for (h, k), v in calls.items()}}
    for axis, key in ((1, "entry"), (2, "credit")):
        result[key] = dict(gaps=cancellation(calls, axis), nests=nesting(calls, axis))
        for h in {u for u, _ in calls}:
            for r in (1, 2):
                weak_dates(calls, axis, h, r)
    return result
