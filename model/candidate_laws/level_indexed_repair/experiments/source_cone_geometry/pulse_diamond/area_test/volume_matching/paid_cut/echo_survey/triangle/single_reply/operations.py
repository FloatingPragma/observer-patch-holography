"""Check local operation costs from actual issue to returned receipt on both placements."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from read import CUT, book, load  # noqa:E402

A, B, C = 312, 444, 724


def read():
    parent = load(CUT / "nested_sources/books-202-1501.json.gz")
    full = load(HERE / "signals.json.gz")
    receipts = json.loads((HERE / "records.json").read_text())
    reference = None
    for m in (10, 11):
        cleared = book(parent["modes"]["location"]["runs"][str(m)]["words"])
        bases = {
            h: parent["sites"][str(h)]["credit"]
            + parent["sites"][str(h)]["debit"]
            + len(cleared.get(h, b""))
            for h in (A, B, C)
        }
        spans = {}
        turns = {}
        preceding_residual = Counter()
        # This linear combination vanishes if the corrected durations are
        # reciprocal on every edge. Keep each home's six costs independent.
        multipliers = {
            (B, A): 2,
            (A, B): -2,
            (A, C): 1,
            (C, A): -1,
            (B, C): -1,
            (C, B): 1,
        }
        for h, k in permutations((A, B, C), 2):
            label = f"{m}/{h}/{k}"
            r = receipts[label]
            words = book(full[label]["words"])

            def span(start, end, bit, preceding=False):
                left, right = r[start], r[end]
                u = left["home"]
                assert u == right["home"]
                begin = left["entry"] - bases[u]
                stop = right["entry"] - bases[u]
                assert 0 < begin < stop <= len(words[u])
                assert words[u][begin - 1] >> 3 & bit and words[u][stop - 1] >> 3 & 2
                shift = int(preceding)
                return tuple(w & 7 for w in words[u][begin - shift : stop - shift])

            w = span("requestIssue", "returnReceipt", 1)
            assert w[-1] >= 3 and r["requestIssue"]["doorOrReceiveSlot"] == 2
            v = span("requestReceipt", "replyIssue", 1)
            assert (
                len(v) == 1
                and v[0] < 3
                and v[0] == r["replyIssue"]["doorOrReceiveSlot"]
            )
            # An alternative calibration charges the opcode at the start
            # of each gap. Read both spans anew from the original events.
            rates = {
                A: (9, 1, 1, 1, 1, 1),
                B: (1, 5, 1, 1, 1, 1),
                C: (1, 1, 1, 1, 1, 9),
            }
            trip = span("requestIssue", "returnReceipt", 1, preceding=True)
            pause = span("requestReceipt", "replyIssue", 1, preceding=True)
            multiplier = multipliers[h, k]
            for op in trip:
                preceding_residual[h, op] += multiplier
            for op in pause:
                preceding_residual[k, op] -= multiplier
            if k == C:
                assert pause == ((5,) if h == A else (3,))
            if h == B:
                # The same two actual receipts bound the third clock gap.
                # Charging its starting entries gives costs b3+b2.
                first = 4103 - bases[B] - 1
                assert tuple(w & 7 for w in words[B][first : first + 3]) == (3, 2, 5)
                assert (
                    r["requestIssue"]["entry"]
                    <= 4103
                    < 4105
                    <= r["returnReceipt"]["entry"]
                )
            elapsed = sum(rates[h][op] for op in trip)
            turnaround = sum(rates[k][op] for op in pause)
            expected = 17 if C in (h, k) else 11
            assert elapsed - turnaround == expected
            spans[h, k] = w
            turns[h, k] = v[0]
        assert preceding_residual == Counter(
            {
                (A, 5): 1,
                (B, 0): 2,
                (B, 2): 2,
                (B, 3): 1,
                (B, 4): 1,
                (B, 5): 1,
                (C, 3): 1,
                (C, 5): -1,
            }
        )
        if reference is not None:
            assert (spans, turns) == reference
        reference = spans, turns
    return reference


def groups(word):
    result = []
    current = []
    for op in word:
        current.append(op)
        if op >= 3:
            result.append(tuple(current))
            current = []
    assert not current
    return result


def verify():
    spans, turns = read()
    assert spans[C, A] == spans[C, B]
    assert (
        spans[A, B] == spans[A, C][: len(spans[A, B])]
        and spans[B, A] == spans[B, C][: len(spans[B, A])]
    )
    dwell = {A: 2, B: 1, C: 1}
    assert all(turns[i, j] == dwell[j] for i, j in spans)

    def twice_short_minus_long(i, j):
        s, t = Counter(spans[i, j]), Counter(spans[i, C])
        return [2 * s[k] - t[k] for k in range(6)]

    a, b = twice_short_minus_long(A, B), twice_short_minus_long(B, A)
    assert a == [0, 0, -1, 0, 0, -1] and b == [2, 0, 1, 0, 2, 1]
    assert (2, 5) in groups(spans[B, C])
    a[dwell[A]] += 1
    b[dwell[B]] += 1
    assert a == [0, 0, 0, 0, 0, -1] and b == [2, 1, 1, 0, 2, 1]
    # A supplied countermodel can depend on the local receipt number. All
    # outgoing operations cost epsilon; the receipt cost can change at each tick.
    schedules = {
        A: [Q(3, 10)] * 2 + [Q(2, 15)] * 3,
        B: [Q(3, 20)] * 4 + [Q(2, 5)],
        C: [Q(1, 5)] * 5,
    }
    epsilon = Q(1, 100)
    long_peer = {A: C, B: C, C: A}
    measured = {}
    for (i, j), word in spans.items():
        schedule = schedules[i]
        g = groups(spans[i, long_peer[i]])
        costs = [
            tick - epsilon * (len(row) - 1)
            for tick, row in zip(schedule, g, strict=True)
        ]
        assert all(x > 0 for x in costs)
        seq = groups(word)
        assert seq == g[: len(seq)]
        measured[i, j] = sum(
            costs[n] + (len(row) - 1) * epsilon for n, row in enumerate(seq)
        )
    assert measured[A, B] == measured[B, A] == Q(3, 5)
    assert all(measured[i, j] == 1 for i, j in measured if C in (i, j))
    assert all(
        measured[i, j] - epsilon == measured[j, i] - epsilon for i, j in measured
    )
    print(
        "Both placements exclude fixed completion costs. Fixed preceding-entry costs fit corrected round trips of 11, 17 and 17."
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("run with assertions enabled")
    verify()
