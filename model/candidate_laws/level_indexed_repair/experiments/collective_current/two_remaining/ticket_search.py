"""Locate a withheld delivery using two disjoint groups of observer records."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "ticket_delays.py"))
clock, books = reader["clock"], reader["books"]


def routes(sites, a, b):
    """Split by hop count. Never give either reader the sender's book."""
    zone = {a: a, b: b}
    queue = [a, b]
    for h in queue:
        for v in sites[h][0]:
            if v not in (-1, 67) and v not in zone:
                queue.append(v)
                zone[v] = zone[h]
    assert set(zone) == sites.keys() - {67}
    return ({h: sites[h] for h in zone if zone[h] == i} for i in (a, b))


def challenges(source, a, b):
    """Only the scorer sees the second ticket in each query."""
    serial = Counter()
    origin = {}
    payers = None
    for issue, peers in clock["groups"](source):
        if not issue:
            payers = peers
            continue
        serial.update(peers)
        if payers is not None and a in peers[:3] and b in peers[:3]:
            # Later undated issues could repeat a side. Use the first.
            i = serial[a] - peers.count(a) + 1
            j = serial[b] - peers.count(b) + 1
            if payers in origin:
                yield origin[payers], i, j
            else:
                origin[payers] = i, j


def panel(group, h, known):
    dates, nodes, arrivals = reader["comparison"](group, known)
    return dates, nodes, [None] + arrivals[67, h]


def reading(view, start, end):
    times, nodes, tickets = view
    a, b = tickets[start], tickets[end]
    return reader["compare"](times, nodes, a, b), nodes[b][0] - nodes[a][0]


def locate(view, start, span):
    """No target number and no access to the first panel or the sender."""
    tickets = view[2]
    intervals, credits = {}, {}
    alternatives = 0
    for j in range(start + 1, len(tickets)):
        delta, count = reading(view, start, j)
        if delta == "payers":
            continue
        alternatives += 1
        assert count not in credits
        credits[count] = j
        if isinstance(delta, int):
            assert delta not in intervals
            intervals[delta] = j
    return intervals.get(span[0]), credits.get(span[1]), alternatives, len(intervals)


def score(data, known):
    total = Counter()
    per_pair = Counter()
    examples = {}
    for seed in books["HELD"]:
        sites = books["unpack"](data, seed)
        books["check"](sites)
        for a, b in combinations(sorted(sites[67][0]), 2):
            left, right = routes(sites, a, b)
            assert not left.keys() & right.keys()
            first = panel(left, a, known)
            second = panel(right, b, known)
            for (i, j), query, answer in challenges(sites[67], a, b):
                total["queries"] += 1
                span = reading(first, i, query)
                if isinstance(span[0], str):
                    total["first_" + span[0]] += 1
                    continue
                guess, local, options, linked = locate(second, j, span)
                true_span = reading(second, j, answer)
                if isinstance(true_span[0], str):
                    total["second_" + true_span[0]] += 1
                    if guess is not None:
                        assert guess != answer
                        total["false_" + true_span[0]] += 1
                        examples.setdefault("false", (seed, a, b, i, j, query, answer, guess, span, true_span))
                    continue
                assert true_span[0] == span[0] and guess == answer
                total["hit"] += 1
                per_pair[a, b] += 1
                total["multiple"] += options >= 2
                total["linked"] += linked >= 2
                if local != answer:
                    total["credit_miss" if local is None else "credit_wrong"] += 1
                    examples.setdefault("credit" if local is None else "wrong",
                                        (seed, a, b, i, j, query, answer, local, span, true_span, options, linked))
    print(dict(total), dict(per_pair))
    print(examples)
    return total, per_pair, examples


def possible(panel, h, start):
    """Bound signed grade differences without fixing a physical delay."""
    dates, nodes, tickets = panel
    a = tickets[start]
    ref, height = dates[a]
    linked = {b[1]: (dates[b][1] - height) // 2 for b in nodes
              if b[0] == h and b[1] >= a[1] and dates[b][0] == ref}
    # Successive local intakes are at least one return apart in this grading.
    limits = {}
    for j in range(start + 1, len(tickets)):
        k = tickets[j][1]
        lower = max(t + k - n for n, t in linked.items() if n <= k)
        upper = min((t + k - n for n, t in linked.items() if n >= k), default=float("inf"))
        assert 0 < lower <= upper
        limits[j] = lower, upper
    return limits


def grade_control(data):
    def grade(group, home):
        adj, nodes, arrivals = clock["graph"](group)
        return clock["label"](adj), nodes, [None] + arrivals[67, home]

    scores = Counter()
    for seed in books["HELD"]:
        sites = books["unpack"](data, seed)
        for a, b in combinations(sorted(sites[67][0]), 2):
            left, right = routes(sites, a, b)
            first, second = grade(left, a), grade(right, b)
            cache = {}
            for (i, j), query, answer in challenges(sites[67], a, b):
                if (i, j) not in cache:
                    cache[i, j] = possible(first, a, i), possible(second, b, j)
                f, g = cache[i, j]
                lo, hi = f[query]
                options = [k for k, (u, v) in g.items() if lo <= v and hi >= u]
                assert answer in options
                scores["queries"] += 1
                scores["unique"] += len(options) == 1
                scores["equal_ordinal"] += query == answer
                scores["equal_offset"] += query - i == answer - j
    print(dict(scores))
    return scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = books["read"]()
    score(data, reader["calibrate"](data, books["TRAIN"]))
    grade_control(data)
