"""Structural controls on the contact graph plus the full archived audit."""

import json

import numpy as np
import pytest

from . import certify


def toy(m=1):
    # Local slot addresses induced by the six edges of a tetrahedron.
    labels = np.tile(np.array([[1, 3, 2], [0, 2, 3], [1, 3, 0], [2, 0, 1]]), (m, 1, 1))
    return labels, np.full_like(labels, 40), np.zeros((m, 4), int)


def test_recheck_all_receipts():
    expected = json.loads((certify.HERE / "verified.json").read_bytes())
    assert json.loads(json.dumps(certify.report())) == expected


def test_slot_graph_against_direct_walks():
    # Every input is unchanged, but even these contacts communicate.
    # More than 64 selected closes checks the bitset representation.
    labels, words, sign = toy(18)
    reverse = certify.mates(labels, words, sign)
    nodes = [(t, h) for t in range(1, len(labels) + 1) for h in range(4)]
    graph = certify.successors(reverse, nodes)
    for t0, h0 in nodes:
        # For an independent check walk forward from one local close.
        todo = [(t0, h0, 0)]
        seen, reachable = set(), set()
        while todo:
            t, h, j = todo.pop()
            if (t, h, j) in seen or t == len(labels):
                continue
            seen.add((t, h, j))
            if j == 3:
                reachable.add((t + 1, h))
                todo.append((t + 1, h, 0))
            else:
                partner = labels[t, h, j]
                k = labels[t, partner].tolist().index(h)
                todo.extend([(t, h, j + 1), (t, partner, k + 1)])
        got = {nodes[k] for k in certify.future(graph, (t0, h0), nodes)}
        assert got == reachable


def test_disagreeing_reports_and_cyclic_slots():
    labels, words, sign = toy()
    words[0, 0, 0] = 30  # local single still single, but peer was not empty
    with pytest.raises(ValueError, match="word reversal"):
        certify.mates(labels, words, sign)
    labels, words, sign = toy()
    sign[0, 1] = 1
    with pytest.raises(ValueError, match="hand mask"):
        certify.mates(labels, words, sign)
    labels[0, 0] = [2, 1, 3]  # 02 before 01 before 12 before 02
    sign[0, 1] = 0
    with pytest.raises(ValueError, match="cycle"):
        certify.successors(certify.mates(labels, words, sign), [(1, 3)])


def test_integer_margin_direction_and_reflection():
    rev = certify.mates(*toy(2))
    a, b, c = (1, 0), (1, 1), (2, 0)
    graph = certify.successors(rev, [a, b, c])
    zero = [0] * 4
    # A one-unit difference at 2**68 disappears under a float conversion.
    n = 1 << 68
    space = [n, n + 1, 0, 0]
    future = [n + 1, n, 0, 0]
    assert (
        certify.verify_pairs([a, b], [zero, space], graph)["spacelike_min"] == 2 * n + 1
    )
    assert (
        certify.verify_pairs([a, c], [zero, future], graph)["timelike_min"] == 2 * n + 1
    )
    for order, pos in [
        ([a, b], [zero, future]),  # spurious direction
        ([a, c], [zero, space]),  # missing direction
        ([a, c], [future, zero]),  # reversed time
        ([a, b], [zero, [n, n, 0, 0]]),  # null instead of strict
        ([a, c], [zero, [float(n), 0, 0, 0]]),
    ]:
        with pytest.raises(ValueError):
            certify.verify_pairs(order, pos, graph)


def test_contacts_are_shared_and_distinct_from_both_closes():
    reverse = certify.mates(*toy(2))
    chain = [(1, 0), (2, 0, 0), (2, 1, 1), (2, 2)]
    graph = certify.successors(reverse, chain)
    for i, e in enumerate(chain):
        assert certify.future(graph, e, chain) == list(range(i + 1, len(chain)))
    reflected = [(1, 0), (2, 1, 0), (2, 2, 0), (2, 2)]
    other = certify.successors(reverse, reflected)
    assert list(graph.values()) == list(other.values())
    with pytest.raises(ValueError, match="duplicate contact"):
        certify.successors(reverse, [chain[1], reflected[1]])
    # Both contacts in the chain can reach close (2,2), but their
    # corresponding local closes need not do so.
    closes = [(2, 0), (2, 1), (2, 2)]
    graph = certify.successors(reverse, closes)
    assert all(not certify.future(graph, e, closes) for e in closes)
