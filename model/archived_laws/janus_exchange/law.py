"""Use the neighbour's first sign on mutual, opposite Janus replies."""

from bisect import insort
from random import Random
from typing import NamedTuple

from ..janus import law, network


class Reply(NamedTuple):
    peer: int
    page: law.Page


class Entry(NamedTuple):
    tick: int
    reply: object | None
    received: tuple
    new: tuple


def instruction(seed, home, r, request):
    """The two independent indexed streams are part of the preparation."""
    rng = Random(f"Janus exchange choice/{seed}/{home}/{r}")
    slot = rng.randrange(3)
    q = rng.randrange(12) if request is None else request
    if q not in network.ports:
        raise ValueError("Request outside the twelve ports")
    source = Random(f"Janus exchange pole/{seed}/{home}/{r}")
    u, _ = law.exact_pole(q, iter(lambda: source.getrandbits(64), None))
    return slot, q, u


def retain(h, own, other, exchange):
    """Only these public readings influence the next input direction."""
    p = own.page
    value = network.pole(p.q, p.w)
    if exchange and other.peer == h:
        b = other.page
        if network.pole(b.q, b.w) == network.opp[value]:
            return network.pole(p.q, b.x * p.y)
    return value


def receive(level, j, h, reply):
    # The published peer address travels as an envelope with the three pulses.
    return Reply(reply.peer, law.relay(level, j, h, reply.page))


def settle(level, seed, opening, request, *, exchange=True, order=0):
    if (
        level not in (0, 1)
        or len(opening) != network.levels()[level][0].n_homes
        or any(p not in network.ports for p in opening)
    ):
        raise ValueError("Invalid opening")

    def write(h, r, old, heard, neighbours):
        p = opening[h] if not r else retain(h, old, heard[old.peer], exchange)
        slot, q, u = instruction(seed, h, r, request(h, r))
        peer = neighbours[slot]
        return Reply(peer, law.service(level, h, peer, p, q, u))

    return settle_pages(level, order, write, receive)


def settle_pages(level, order, write, receive):
    """At each home, commit the first reply immediately. Later pages read
    only earlier versions. A last receipt follows coverage on these screens.
    """
    if not __debug__:
        raise RuntimeError("Janus needs enabled consistency checks")
    if level not in (0, 1) or order not in (0, 1, 2):
        raise ValueError("Invalid screen or schedule")
    near = network.levels()[level][0].across.tolist()
    n = len(near)
    books = [[] for _ in near]
    known = [{} for _ in near]
    live = set(range(n))
    chooser = Random(967)
    ready = sorted(live)
    while live:
        if not ready:
            raise RuntimeError("No ready home")
        h = (
            chooser.choice(ready)
            if order == 2
            else ready[-1] if order == 1 else ready[0]
        )
        r = len(books[h])
        final = len(known[h]) == n
        added = {}
        heard = {}
        if r:
            for j in near[h]:
                prior = books[j][r - 1]
                if prior.reply is None:
                    raise RuntimeError("Unequal coverage radii")
                heard[j] = receive(level, j, h, prior.reply)
                for origin, report in prior.new:
                    copy = receive(level, j, h, report)
                    if origin not in known[h]:
                        known[h][origin] = copy
                        added[origin] = copy
                    if known[h][origin] != copy:
                        raise ValueError("Incompatible first reports")
        if final:
            written = None
            live.remove(h)
        else:
            if r and not added:
                raise RuntimeError("No growth before coverage")
            written = write(h, r, books[h][-1].reply if r else None, heard, near[h])
            if not r:
                known[h][h] = added[h] = written
        tick = network.hand(r)["version"]
        books[h].append(
            Entry(tick, written, tuple(heard.items()), tuple(sorted(added.items())))
        )
        # Only h advanced. Its neighbours can become ready but cannot lose
        # readiness. Keep the same sorted choices for all three schedules.
        ready.remove(h)
        for k in (h, *near[h]):
            if k in live and k not in ready and all(
                len(books[j]) >= len(books[k]) for j in near[k]
            ):
                insort(ready, k)
    return tuple(map(tuple, books))
