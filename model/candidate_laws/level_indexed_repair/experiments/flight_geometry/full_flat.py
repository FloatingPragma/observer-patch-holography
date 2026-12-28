"""Extend the flat construction to every recorded event of each grant-15 opening."""

from collections import defaultdict, deque
from graphlib import TopologicalSorter
from heapq import heappop, heappush
from itertools import pairwise
from hashlib import sha256


def corner_order(before, after, chain, favored):
    ready = [[], []]
    counts = {e: len(p) for e, p in before.items()}
    for e, n in counts.items():
        if n == 0:
            heappush(ready[chain[e]], e)
    output = []
    while any(ready):
        slot = favored if ready[favored] else 1 - favored
        e = heappop(ready[slot])
        output.append(e)
        for successor in after[e]:
            counts[successor] -= 1
            if counts[successor] == 0:
                heappush(ready[chain[successor]], successor)
    assert len(output) == len(before)
    return {e: i for i, e in enumerate(output)}


def full(mode, books, sink, geometry, curves):
    before, after = geometry.decode(books, sink)
    sequence = list(TopologicalSorter(before).static_order())
    positions = {e: i for i, e in enumerate(sequence)}
    ancestors = []
    for e in sequence:
        upper = 0
        for p in before[e]:
            j = positions[p]
            upper |= ancestors[j] | (1 << j)
        ancestors.append(upper)

    # Unit names below are a chain-cover device. Once two units are eligible,
    # the conventional first-in-first-out attribution has no physical significance.
    trigger = (19, 2, 649)
    at = defaultdict(deque)
    at[0].append(0)
    in_flight = {}
    chain = {}
    paths = [[], []]
    for e in sequence:
        u, side, ordinal, observed = e
        address = (u, side, ordinal)
        v = books[str(u)]["near"][side]
        if observed:
            owner = in_flight.pop(address)
            at[v].append(owner)
            if mode == "mixed" and address == trigger:
                at[8].append(1)
        else:
            owner = at[u].popleft()
            if v != sink:
                in_flight[address] = owner
            if mode == "funded" and address == trigger:
                at[19].append(1)
        paths[owner].append(e)
        chain[e] = owner
    assert not in_flight and all(not currently for currently in at.values())
    assert sum(map(len, paths)) == len(sequence)
    for branch in paths:
        for a, b in pairwise(branch):
            assert ancestors[positions[b]] & (1 << positions[a])

    left = corner_order(before, after, chain, 0)
    right = corner_order(before, after, chain, 1)
    coords = {e: (left[e], right[e]) for e in sequence}
    tracks = geometry.station_tracks(books, coords)
    check = geometry.check_minkowski(coords, sequence, ancestors, {}, tracks)
    assert check["nullTickets"] == 0
    _, clocks = curves(coords, tracks, 2, 1)
    count = len(sequence)
    precedence = sum(m.bit_count() for m in ancestors)
    identity = "".join(f"{e}:{coords[e]}\n" for e in sorted(sequence)).encode()
    return dict(
        events=count,
        properComparablePairs=precedence,
        incomparablePairs=count * (count - 1) // 2 - precedence,
        chainLengths=list(map(len, paths)),
        flatScale=2,
        endpointCoordinateSHA256=sha256(identity).hexdigest(),
        **clocks,
    )
