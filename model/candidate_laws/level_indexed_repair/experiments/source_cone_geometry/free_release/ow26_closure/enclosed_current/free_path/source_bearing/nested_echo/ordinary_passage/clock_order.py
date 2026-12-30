"""Infer the affine clock ratios allowed by every signed causal path in two books."""

from collections import defaultdict
from fractions import Fraction


def order(books, sent, received):
    after = defaultdict(set)
    marks = {}
    for key, tape in books.items():
        home = int(key)
        credit = 0
        for i, op in enumerate(bytes.fromhex(tape), 1):
            if i > 1:
                after[home, i - 1].add((home, i))
            if op >= 3:
                credit += 1
                if home in (18, 35):
                    marks[home, credit] = home, i
    for edge, (issue, _) in sent.items():
        u, v, _ = edge
        receipt, _ = received[edge]
        after[u, issue].add((v, receipt))

    def downstream(start):
        stack = list(after[start])
        seen = set()
        while stack:
            event = stack.pop()
            if event not in seen:
                seen.add(event)
                stack.extend(after[event])
        assert start not in seen
        return seen

    links = set()
    for origin, start in marks.items():
        future = downstream(start)
        links.update((origin, dest) for dest, event in marks.items()
                     if origin[0] != dest[0] and event in future)
    return links


def ratio(links):
    # Credit i at 35 has date i in its own units. Credit j at 18 has date phase+j*p.
    # Each 35-to-18 causal chain puts a lower bound on phase; the converse puts an upper.
    lower_phase = [(i, j) for ((u, i), (v, j)) in links if u == 35 and v == 18]
    upper_phase = [(k, m) for ((u, m), (v, k)) in links if u == 18 and v == 35]
    low = Fraction(0)
    high = None
    for i, j in lower_phase:
        for k, m in upper_phase:
            # Need i-j*p < k-m*p. The face value below is the closure of the strict domain.
            if j == m:
                assert i < k
            else:
                endpoint = Fraction(i-k, j-m)
                if j > m:
                    low = max(low, endpoint)
                else:
                    high = endpoint if high is None else min(high, endpoint)
    return low, high


def verify(arm, books, sent, received):
    links = order(books, sent, received)
    bounds = ratio(links)
    expected = {
        "blank": (0, None), "early": (Fraction(2, 3), Fraction(3, 2)),
        "passage": (Fraction(2, 3), Fraction(3, 2)), "late": (2, 1),
    }
    assert bounds == expected[arm]
    if arm == "passage":
        assert {((35, 1), (18, 2)), ((18, 4), (35, 4)),
                ((18, 1), (35, 1)), ((35, 3), (18, 4))} <= links
    if arm == "late":
        assert {((35, 1), (18, 2)), ((18, 3), (35, 2)),
                ((35, 4), (18, 4))} <= links
    return bounds
