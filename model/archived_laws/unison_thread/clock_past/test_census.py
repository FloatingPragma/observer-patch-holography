"""Independent six-anchor census using local slots instead of service layers.

The counts exclude the anchors. For alternative orders also exclude the
63 query events and condition on all directed comparisons to those queries.
This is a test of one-event extensions of a finite order. It does not
vary the repair or claim that a given change is reachable on the network.
"""

from collections import Counter
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
import pytest

from . import certify
from .repeat import read

HERE = Path(__file__).parent
ALL = (1 << 6) - 1
LIMIT = 75


def flow(row, start, step):
    """Sets of reachable selected closes on both ends of every appointment.

    step = -1 traces to the preceding contact, +1 to the following one.
    The base case is the known state at this side of the local write.
    """
    cache = [None] * len(row)

    def trace(i):
        if cache[i] is None:
            j = row[i]
            cache[i] = cache[j] = -1
            a = trace(i + step) if 0 <= i % 3 + step < 3 else start[i // 3]
            b = trace(j + step) if 0 <= j % 3 + step < 3 else start[j // 3]
            cache[i] = cache[j] = a | b
        assert cache[i] >= 0
        return cache[i]

    sites = [trace(3 * h + (2 if step == -1 else 0)) for h in range(len(start))]
    contacts = [x for i, x in enumerate(cache) if i < row[i]]
    assert 2 * len(contacts) == len(cache)
    return sites, contacts


def valid_extension(after, left, right):
    """Explicitly extend the 69-point order by one row and column."""
    bit = 1 << len(after)
    ext = [row | (bit if left >> i & 1 else 0) for i, row in enumerate(after)] + [right]
    return all(
        not (row >> i & 1)
        and all(not (x & ~row) for j, x in enumerate(ext) if row >> j & 1)
        for i, row in enumerate(ext)
    )


def possible(before, after):
    """Generate feasible masks for one new vertex by finite order extension.

    The six anchors are the low bits. A predecessor set must be downward
    closed, its future upward closed, and every predecessor must already
    precede each successor. These conditions suffice by inserting one point.
    """
    splits = []
    for past in range(64):
        for future in range(64):
            if past & future:
                continue
            if all(
                not ((past >> i) & 1)
                or (not (before[i] & ALL & ~past) and not (future & ~after[i]))
                for i in range(6)
            ) and all(
                not ((future >> i) & 1) or not (after[i] & ALL & ~future)
                for i in range(6)
            ):
                splits.append((past, future))

    @lru_cache(None)
    def masks(p, q):
        # Hold fixed all comparisons with the other 63 selected events.
        must_p = must_q = can_p = can_q = 0
        for i in range(6):
            left, right = before[i] & ~ALL, after[i] & ~ALL
            if right & p:
                must_p |= 1 << i
            if left & q:
                must_q |= 1 << i
            if not (left & ~p or q & ~right):
                can_p |= 1 << i
            if not (right & ~q or p & ~left):
                can_q |= 1 << i
        return {
            (a, b)
            for a, b in splits
            if not (must_p & ~a or must_q & ~b or a & ~can_p or b & ~can_q)
        }

    return splits, masks


def census(second):
    source = HERE / ("repeat/last.json" if second else "last.json")
    doc = json.loads(source.read_bytes())
    if second:
        _, lab, words, sign = read.unpack()
        reverse = certify.mates(lab, words, sign)
    else:
        _, reverse, words, sign = certify.packet()
    m, n = sign.shape
    chosen = doc["anchors"] + [
        doc["queries"][str(i)] for i in range(64) if str(i) in doc["queries"]
    ]
    assert len(chosen) == 69 and len({tuple(e) for e in chosen}) == 69
    # Also run the separate complete traversal through the last write.
    # This checks that the local slots continue to form an acyclic graph
    # even after no further distinctions are possible among the masks.
    events = list(map(tuple, chosen))
    graph = certify.successors(reverse, events)
    assert [certify.future(graph, e, events) for e in events] == doc["future"]
    tags = [{} for _ in range(LIMIT)]
    for i, (t, h) in enumerate(chosen):
        assert 1 <= t <= LIMIT and sign[t - 1, h]
        tags[t - 1][h] = 1 << i
    # Once all homes contain every selected vertex, every later contact
    # remains downstream of all of them, even across unchanged loads.
    ends = [0] * n
    forward = []
    for t in range(m):
        row = reverse[t].ravel().tolist()
        closes, contacts = flow(row, ends, -1)
        forward.append((closes, contacts))
        ends = closes.copy()
        if t < LIMIT:
            for h, bit in tags[t].items():
                ends[h] |= bit
        if t + 1 >= LIMIT and min(ends) == (1 << len(chosen)) - 1:
            break
    stop = len(forward)
    assert stop >= LIMIT
    ends = [0] * n
    back = []
    for t in reversed(range(stop)):
        row = reverse[t].ravel().tolist()
        back.append(ends.copy())
        if t < LIMIT:
            for h, bit in tags[t].items():
                ends[h] |= bit
        ends, contacts = flow(row, ends, 1)
        back[-1] = (back[-1], contacts)
    back.reverse()
    before = [forward[t - 1][0][h] for t, h in chosen]
    after = [back[t - 1][0][h] for t, h in chosen]
    assert all(
        bool(a & (1 << j)) == bool(before[j] & (1 << i))
        for i, a in enumerate(after)
        for j in range(len(chosen))
    )
    assert [[j for j in range(len(chosen)) if a >> j & 1] for a in after] == doc[
        "future"
    ]
    assert sum(x.bit_count() for x in after) == doc["directed"]
    (missing,) = [k for k, c in enumerate(doc["sharp75"]) if not c]
    splits, masks = possible(before, after)
    legal = [(a, b) for a, b in splits if a | b == missing]
    # Explicitly add the new vertex to the entire 69-point order.
    for a, b in legal:
        left = a
        right = b
        for i in range(6):
            if a >> i & 1:
                left |= before[i]
            if b >> i & 1:
                right |= after[i]
        assert ((left | right) & ALL) == missing
        assert valid_extension(after, left, right)
    hist = {k: Counter() for k in ("sharp75", "sharp", "closes", "contacts")}
    homes = [set() for _ in range(n)]
    first = {}
    options = {k: Counter() for k in ("sharp75", "unread", "contacts")}
    near = Counter()
    one_flip = {}
    tightest = {}
    for t, ((cp, mp), (cq, mq)) in enumerate(zip(forward, back, strict=True)):
        for scope, ls, rs in [("closes", cp, cq), ("contacts", mp, mq)]:
            for h, (left, right) in enumerate(zip(ls, rs, strict=True)):
                assert not (left & right)
                point = scope == "closes" and t < LIMIT and h in tags[t]
                if point and tags[t][h] & ALL:
                    continue
                bits = (left | right) & ALL
                hist[scope][bits] += 1
                group = scope
                if scope == "closes":
                    group = "unread"
                    if sign[t, h]:
                        hist["sharp"][bits] += 1
                        if t < LIMIT:
                            group = "sharp75"
                            hist["sharp75"][bits] += 1
                            homes[h].add(bits)
                            first.setdefault(bits, [t + 1, h])
                if not point and t < LIMIT:
                    directed = masks(left & ~ALL, right & ~ALL)
                    assert (left & ALL, right & ALL) in directed
                    allowed = {a | b for a, b in directed}
                    # Can only one of the six directed comparisons change?
                    # Hold fixed the other five and all 63 query comparisons.
                    if missing in allowed:
                        tightest[group] = min(tightest.get(group, 64), len(allowed))
                        diff = missing ^ bits
                        if diff.bit_count() == 1 and any(
                            a | b == missing
                            and ((a ^ (left & ALL)) | (b ^ (right & ALL))) == diff
                            for a, b in directed
                        ):
                            # Check the proposed change against the entire
                            # 70-event order independently of the masks code.
                            assert any(
                                valid_extension(
                                    after, (left & ~ALL) | a, (right & ~ALL) | b
                                )
                                for a, b in legal
                                if ((a ^ (left & ALL)) | (b ^ (right & ALL))) == diff
                            )
                            near[group] += 1
                            if group not in one_flip:
                                if scope == "contacts":
                                    rev = reverse[t].reshape(-1)
                                    addr = int(
                                        np.flatnonzero(np.arange(len(rev)) < rev)[h]
                                    )
                                    place = (addr // 3, addr % 3)
                                else:
                                    place = (h,)
                                one_flip[group] = (t + 1, *place, bits)
                    options[group][len(allowed) == 2, missing in allowed] += 1

    hist["closes"][ALL] += (m - stop) * n
    hist["contacts"][ALL] += (m - stop) * n * 3 // 2
    hist["sharp"][ALL] += int(np.count_nonzero(sign[stop:]))
    for k, counts in hist.items():
        assert [counts[i] for i in range(64)] == doc[k], k
        assert counts[missing] == 0
    assert {str(k): v for k, v in first.items()} == doc["queries"]
    assert not doc.get("extra") and not doc.get("additional")
    assert doc.get("missing", [missing]) == [missing]
    assert sum(hist["sharp"].values()) == np.count_nonzero(sign) - 6
    assert sum(hist["closes"].values()) == m * n - 6
    assert sum(hist["contacts"].values()) == words.size // 2
    return dict(
        missing=missing,
        legal=legal,
        stop=stop,
        counts={k: sum(c.values()) for k, c in hist.items()},
        homes_two=sum(len(s) == 2 for s in homes),
        two_choices={
            k: sum(v for (two, _), v in c.items() if two) for k, c in options.items()
        },
        admits_missing={
            k: sum(v for (_, ok), v in c.items() if ok) for k, c in options.items()
        },
        minimum_choices=tightest,
        single_change=near,
        example=one_flip,
    )


@pytest.mark.parametrize("second", [False, True])
def test_census(second):
    result = census(second)
    print(json.dumps(result))
    assert result["legal"]
    assert all(m > 2 for m in result["minimum_choices"].values())
    assert all(result["single_change"][k] > 0 for k in result["admits_missing"])
