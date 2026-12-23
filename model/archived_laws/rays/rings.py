"""All directed sides. Same conditional contact operation and full publication as the path."""

from random import Random

from .law import P, execute


def programme(screen, index, parent=None):
    meta, adj, F, at, sides, _ = screen
    addresses = {}
    starts = {}
    laps = {}
    for a in sorted({u for u, v in sides}):
        edges = sorted(e for e in sides if e[0] == a)
        outgoing = {sides[e]: e for e in edges}
        assert len(outgoing) == len(edges) in (5, 6)
        if parent is not None and a in parent:
            old = parent[a]
            (edge,) = [e for e in edges if (sides[e] // 4, sides[e[::-1]] // 4) == old]
        else:
            edge = Random(f"{index}/start/{a}").choice(edges)
        marker = edge
        starts[a] = (sides[edge], sides[edge[::-1]])
        questions = {}
        for rank in range(1, len(edges) + 1):
            k = (a, rank)
            addresses[k] = edge
            questions[k] = Random(f"{index}/command/{k}").randrange(12)
            edge = outgoing[sides[edge[::-1]]]
        assert edge == marker
        laps[a] = (questions, bool(Random(f"{index}/polarity/{a}").getrandbits(1)))
    assert set(addresses.values()) == set(sides)
    return (*screen[:-1], addresses), starts, laps


def run(screen, index, laps, setting=P, reverse=False):
    """The marked rule always replaces the table and closes every lap."""
    return execute(screen, index, laps, setting, reverse)
