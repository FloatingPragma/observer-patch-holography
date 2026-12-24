"""Two Janus comparisons share a pole. Agreement of one sign permits exchange."""

from random import Random
from typing import NamedTuple

from ..janus import law as janus, network
from ..janus_exchange import law as exchange


class Report(NamedTuple):
    peer: int
    left: janus.Page
    right: janus.Page


def opening(level, seed, places, *, skew=False):
    n = network.levels()[level][0].n_homes
    if len(set(places)) != len(places) or any(h not in range(n) for h in places):
        raise ValueError("Invalid reversal")
    rows = []
    for h in range(n):
        rng = Random(f"Janus pair preparation/{seed}/{h}")
        p = rng.randrange(12)
        a = network.opp[p] if h in places else p
        rows.append((a, rng.randrange(12) if skew else p))
    return rows


def instruction(seed, h, r, q, split):
    """Split is the probability numerator out of eight after the initial page."""
    slot, q, u = exchange.instruction(seed, h, r, q)
    if r and split:
        source = Random(f"Janus pair control/{seed}/{h}/{r}")
        if source.randrange(8) < split:
            v, _ = janus.exact_pole(q, iter(lambda: source.getrandbits(64), None))
            return slot, q, u, v
    return slot, q, u, u


def retain(h, own, other, enabled):
    a, b = own.left, own.right
    x = a.x
    if enabled and other.peer == h and b.x == other.right.x:
        x = other.left.x
    return network.pole(a.q, x * a.y), network.pole(b.q, b.w)


def relay(level, j, h, report):
    return Report(
        report.peer,
        janus.relay(level, j, h, report.left),
        janus.relay(level, j, h, report.right),
    )


def uniform(h, r):
    return None


def settle(level, seed, start, question=uniform, *, order=0, enabled=True, split=0):
    """Only the written reports enter the next comparison."""
    if (
        level not in (0, 1)
        or len(start) != network.levels()[level][0].n_homes
        or split not in range(9)
    ):
        raise ValueError("Invalid screen, opening or split rate")
    if any(a not in network.ports or b not in network.ports for a, b in start):
        raise ValueError("Invalid direction")

    def write(h, r, old, heard, neighbours):
        a, b = start[h] if not r else retain(h, old, heard[old.peer], enabled)
        slot, q, u, v = instruction(seed, h, r, question(h, r), split)
        peer = neighbours[slot]
        return Report(
            peer,
            janus.service(level, h, peer, a, q, u),
            janus.service(level, h, peer, b, q, v),
        )

    return exchange.settle_pages(level, order, write, relay)
