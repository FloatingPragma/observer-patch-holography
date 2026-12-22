"""Blinding controls on artificial orders. No use of the fresh answers."""

import itertools
import numpy as np
import pytest

from . import audit


def transitive_extension(after, p, q):
    """Explicit matrix extension to check the fast bitset rule."""
    n = len(after)
    edges = np.zeros((n + 1, n + 1), dtype=np.int32)
    for i, row in enumerate(after):
        for j in range(n):
            edges[i, j] = row >> j & 1
        edges[i, n] = p >> i & 1
        edges[n, i] = q >> i & 1
    return not np.any((edges @ edges > 0) & (edges == 0))


def test_both_directions_and_forced_answers():
    # 0 < 1 < 6 and 2 < 5, with 6 an additional non-anchor.
    after = (66, 64, 32, 0, 0, 0, 0)
    decide = audit.predictor(after, 5)
    for pattern in itertools.product(range(3), repeat=len(after)):
        p = sum(1 << j for j, v in enumerate(pattern) if v == 1)
        q = sum(1 << j for j, v in enumerate(pattern) if v == 2)
        if not transitive_extension(after, p, q):
            continue
        for i in range(6):
            bit = 1 << i
            a, b = p & ~bit, q & ~bit
            no = transitive_extension(after, a, b)
            yes = transitive_extension(after, a | bit, b) or transitive_extension(
                after, a, b | bit
            )
            masks = {((a | b) & 63), ((a | b) & 63) | bit}
            expected = None
            if no and yes and 5 in masks:
                expected = (5 & bit) == 0
            assert decide(i, a, b) == (no and yes, expected)
    with pytest.raises(ValueError, match="unmasked"):
        decide(0, 1, 0)


def test_hidden_answer_never_selects_its_own_prediction():
    # Incomparable panel. Change exactly the held relation to anchor zero.
    # Other tasks on this event can see the changed comparison.
    order = (0,) * 6
    event = (1, 9)
    for missing, guess in [(1, False), (0, True)]:
        label = event + (0,)
        for past, future in [(0, 0), (1, 0), (0, 1)]:
            result = audit.score([(event, past, future)], order, missing)
            predicted = result["singles"]["unread"]
            assert label in predicted["comparable" if guess else "incomparable"]
            miss = any(r["name"] == label for r in result["misses"])
            assert miss == ((past | future) != int(guess))
            assert (
                result["always_comparable"] + result["always_incomparable"]
                == result["total"]
            )
            assert result["passed"] + len(result["misses"]) == result["total"]


def test_traces_recognize_both_contact_halves_and_closes():
    labels = np.tile(np.array([[1, 3, 2], [0, 2, 3], [1, 3, 0], [2, 0, 1]]), (4, 1, 1))
    rev = audit.certify.mates(labels, np.full_like(labels, 40), np.zeros((4, 4), int))
    chosen = [(1, 0), (2, 3), (3, 1), (4, 2)]
    rows = list(audit.traces(rev, chosen))
    assert len(rows) == 4 * (4 + 6)
    vertices = [e[:3] for e, _, _ in rows]
    graph = audit.certify.successors(rev, vertices)
    for e, p, q in rows:
        target = e[:3]
        assert p == sum(
            1 << j for j, v in enumerate(chosen) if graph[v][1] & graph[target][0]
        )
        assert q == sum(
            1 << j for j, v in enumerate(chosen) if graph[target][1] & graph[v][0]
        )
        if len(e) > 2:
            t, h, k, a, b = e
            assert labels[t - 1, h, k] == a and labels[t - 1, a, b] == h
