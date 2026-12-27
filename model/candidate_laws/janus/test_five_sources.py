"""Exclusive pairs in Janus v1. A fresh delivery can omit earlier sources."""

from itertools import combinations

import pytest

from . import law, network
from .fields.geometry import dependencies
from .fields.readings import decode, distance


def native(n):
    seed, digest = {
        20: (1044, "89bc5f41f0757bc5e8c0a0edf2171f8464143786009469d553f87152470a1f79"),
        80: (2012, "880f3dc88185128da57bf1840065fd5a041c29d7f3bc92e646aee6c09e51d05b"),
    }[n]
    pages, books, _, clocks = law.run(int(n == 80), law.opening(n, seed), order=2)
    assert network.digest(pages, books) == digest
    assert books[0][-1] == books[1][-1]
    seals = [books[0][-1][i] for i in range(n)]
    return books, decode(seals), clocks[0][-1]


def test_counting_only_fresh_seals_manufactures_all_ten_pairs():
    books, _, _ = native(20)
    marks = set(range(5))
    fresh = {tuple(sorted(marks & (log[r].keys() - log[r-1].keys())))
             for log in books[5:10] for r in (2, 3)}
    assert fresh == set(combinations(range(5), 2))
    cumulative = {tuple(sorted(marks.intersection(book))) for log in books for book in log}
    assert {pair for pair in cumulative if len(pair) == 2} == {
        (0, 1), (0, 2), (1, 3), (2, 4), (3, 4),
    }


@pytest.mark.parametrize("n,slots,missing", [
    (20, {15: 2, 8: 1, 18: 2, 12: 3, 6: 1}, (12, 15)),
    (80, {77: 1, 16: 2, 70: 3, 62: 2, 46: 2}, (16, 70)),
])
def test_nine_exclusive_pairs_in_two_receivers_pasts(n, slots, missing):
    # Mark replies by author and one-based slot. Later replies can carry copies.
    books, graph, width = native(n)
    past = [{i} for i in range(n * width)]
    for a, b in sorted(dependencies(graph, width), key=lambda edge: edge[1] % width):
        past[b].update(past[a])
    shared = past[width-1] & past[2*width-1]
    marks = {h: h*width + slot-1 for h, slot in slots.items()}
    pairs = set()
    for h, log in enumerate(books):
        for r, book in enumerate(log):
            event = h*width + 3 + r
            heard = {i for i, index in marks.items() if index in past[event]}
            # Check independently from the actual signed prefix in each seal.
            seen = set()
            for j, (own, inbox) in book.items():
                for author, prefix in zip([j, *graph[j]], [own, *inbox], strict=True):
                    if author in slots and len(prefix) >= slots[author]:
                        assert prefix == books[0][-1][author][0][:len(prefix)]
                        seen.add(author)
            assert heard == seen
            if event in shared and len(heard) == 2:
                pairs.add(tuple(sorted(heard)))
    assert pairs == set(combinations(sorted(slots), 2)) - {missing}


def test_common_trigger_from_ada():
    # Selected after inspecting the settlement. These are causal dependencies,
    # not a detector control or a count of received light rays.
    books, graph, width = native(80)

    d = distance(graph)
    releases = [(6, 7), (9, 7), (4, 8), (3, 8), (13, 8)]
    assert width == 15
    assert all(4 + d[0][i] <= t for i, t in releases)
    edges = {}
    for h, log in enumerate(books):
        for t in range(4, width + 1):
            reached = {i for i, r in releases if r + d[i][h] <= t}
            assert reached == {i for i, r in releases if t >= r and i in log[t-r]}
            if len(reached) == 2:
                edges.setdefault(tuple(sorted(reached)), []).append((h, t))
    assert set(edges) == set(combinations(sorted(i for i, _ in releases), 2)) - {(3, 13)}
    for alternatives in edges.values():
        assert any(all(t + d[h][k] <= width for k in (0, 4, 8, 11)) for h, t in alternatives)


@pytest.mark.parametrize("n,expected,home_zero", [
    (20, (80, 20), (4, 1)),
    (80, (3440, 3200), (42, 39)),
])
def test_first_seal_need_not_time_first_light(n, expected, home_zero):
    # One receiver infers all contact distances from the signed prefixes.
    # A branch inside the open interval rules out a prompt null contact
    # in any smooth globally hyperbolic chart reflecting the entire order.
    logs, graph, _ = native(n)
    d = distance(graph)
    multiple, branched = set(), set()
    for b in range(n):
        routes = {b: 1}
        for a in sorted(d[b], key=d[b].get)[1:]:
            first = [h for h in graph[a] if d[b][h] < d[b][a]]
            last = [h for h in graph[b] if d[a][h] < d[a][b]]
            routes[a] = sum(routes[h] for h in first)
            if routes[a] > 1:
                multiple.add((a, b))
            if routes[a] > min(len(first), len(last)):
                branched.add((a, b))
    assert tuple(map(len, (multiple, branched))) == expected
    assert tuple(sum(b == 0 for a, b in pairs) for pairs in (multiple, branched)) == home_zero

    # Independent check from the collections themselves. Each interval
    # layer consists of relays on some path to the first receipt.
    when = [{a: t for t, entry in reversed(list(enumerate(log))) for a in entry}
            for log in logs]
    for b, log in enumerate(logs):
        for a, end in when[b].items():
            if a == b:
                continue
            layers = [{h for h in log[end-t] if a in logs[h][t]} for t in range(end+1)]
            assert layers[0] == {a} and layers[-1] == {b}
            assert (max(map(len, layers)) > 1) == ((a, b) in multiple)
            fork = any(len(logs[h][1].keys() & layers[j]) > 1
                       for t in range(1, end) for h in layers[t] for j in (t-1, t+1))
            assert fork == ((a, b) in branched)
    if n == 80:
        # Seal 14 reaches two independent entries that both feed home 4
        # before the first receipt at 0. Version four is the local seal.
        assert when[0][14] == 4 and when[0][4] == 1
        assert {h for h in logs[4][1] if 14 in logs[h][2]} == {7, 12}
        assert (14, 0) in branched
