"""At one entrance to 7 per step, test both centres on every starting class."""

from collections import Counter, defaultdict
from gzip import decompress
from itertools import combinations
import json
from operator import itemgetter
from pathlib import Path

PARENTS = (0, 0, 0, 2, 2, 3, 6, 3, 8, 9, 9)
PERIOD = 12110
# Centre, ordered neighbours, individual marks, pair marks in order 12,13,23.
CENTRES = (
    (0, (1, 2, 3), (7042, 7398, 7482), (3754, 3838, 4194)),
    (3, (6, 8, 0), (7185, 7237, 7482), (3742, 3987, 4039)),
)


def openings(doors):
    """The only possible closed last-door paths on this tree are mutual pairs."""
    edges = list(enumerate(PARENTS, 1))
    assert len(doors) == 12
    for i, row in enumerate(doors):
        peers = [a + b - i for a, b in edges if i in (a, b)]
        assert sorted(row) == sorted(peers + [-1] * (3 - len(peers)))
    prefixes = [(i,) for i in range(3)]
    for child, parent in edges:
        prefixes = [
            s + (j,)
            for s in prefixes
            for j in range(3)
            if doors[child][j] != parent or doors[parent][s[parent]] != child
        ]
    return set(prefixes)


def advance(doors, state, inlet=7):
    """Follow one separated payment, starting just after the last issues."""
    hand = list(state)
    v = inlet
    while v != -1:
        hand[v] = (hand[v] + 1) % 3
        v = doors[v][hand[v]]
    return tuple(hand)


def inspect(doors, orbit, centre, neighbours, singles, pairs):
    # Retain door numbers, including the two distinguishable exits of a leaf.
    key = itemgetter(*neighbours)
    counts = defaultdict(Counter)
    for state in orbit:
        counts[key(state)][doors[centre][state[centre]]] += 1
    assert len(counts) == 26  # All triples except three neighbours pointing in.
    marks = Counter()
    for triple, outcomes in counts.items():
        incoming = frozenset(
            v for v, j in zip(neighbours, triple, strict=True) if doors[v][j] == centre
        )
        assert set(outcomes) == set(neighbours) - incoming
        assert len(set(outcomes.values())) == 1
        for payee, n in outcomes.items():
            marks[incoming | {payee}] += n
    assert marks.total() == PERIOD
    assert (
        tuple(sum(n for m, n in marks.items() if i in m) for i in neighbours) == singles
    )
    assert (
        tuple(
            sum(n for m, n in marks.items() if i in m and j in m)
            for i, j in combinations(neighbours, 2)
        )
        == pairs
    )
    assert marks[frozenset(neighbours)] == 1974


def check():
    records = json.loads(
        decompress(Path(__file__).with_name("books.json.gz").read_bytes())
    )
    placements = {}
    for row in records:
        if row["kind"] != "long":
            continue
        sites = row["sites"][:12]
        assert len(set(sites)) == 12
        doors = [
            [sites.index(v) if v in sites else -1 for v in d] for d in row["doors"][:12]
        ]
        assert placements.setdefault(row["level"], (sites, doors)) == (sites, doors)
    assert set(placements) == {2, 202}
    for level, (sites, doors) in placements.items():
        remaining = openings(doors)
        assert len(remaining) == 108990
        for _ in range(9):
            start = state = next(iter(remaining))
            orbit = []
            for _ in range(PERIOD):
                remaining.remove(state)  # A repeat or intersection fails immediately.
                orbit.append(state)
                state = advance(doors, state)
            assert state == start
            for centre in CENTRES:
                inspect(doors, orbit, *centre)
        assert not remaining
        print(
            "Level",
            level,
            "buyer",
            sites[7],
            "9 disjoint orbits of",
            PERIOD,
            "at both centres",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
