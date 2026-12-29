"""Two controls for Janus Scatter, using the stopped Janus Interval walk."""

from ...janus import law, network


def mark(rng):
    height = 1
    while height:
        step = rng.randrange(3)
        if not step:
            return True
        height += 1 if step == 2 else -1
    return False


def draw(rng):
    q = rng.randrange(12)
    y = 1 if rng.getrandbits(1) else -1
    on = bool(rng.getrandbits(1)) and mark(rng)
    while True:
        u = rng.randrange(12)
        if law.aligned(q, u) == on:
            return q, y, u


def page(level, h, peer, p, ticket, mask=None):
    """Orient the private probe before the ordinary two-sign exchange."""
    q, sign, u = ticket
    y = sign if mask is None else mask
    if network.side(q, u) != y:
        u = network.opp[u]
    return law.service(level, h, peer, p, q, u)


def pairs(level, h, neighbours, shift, ps, outgoing, rng, tags=None):
    tickets = [draw(rng) for _ in range(6)]
    if tags is not None:
        for i in range(3):
            b = tags[(i-shift) % 3]
            if b:
                q, _, u = tickets[2*i]
                tickets[2*i] = q, b, u
    for i, p in enumerate(ps):
        first = page(level, h, neighbours[(i+shift) % 3], p, tickets[2*i])
        k = (i-shift) % 3
        y = outgoing[k] * tickets[2*((i+1) % 3)][1] * tickets[2*((i+2) % 3)][1]
        m = network.pole(first.q, first.w)
        yield first, page(level, h, neighbours[k], m, tickets[2*i+1], y)
