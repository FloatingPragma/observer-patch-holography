"""An echo on one contact steers the next three signed Janus readings."""
from random import Random

from ...janus import law, network
from ...janus.fields.transit.erasure import choose, odd
from ...janus_exchange.law import settle_pages
from ...janus_turn.law import receive

A, B = 0, 1


def steer(inputs, away, echo, k, reverse, literal=False):
    """Use only the received signs and new reports. No probability threshold."""
    a, b = away[k], echo[k]
    # The first version compared the two raw first reports. The echo
    # requires transporting the outward answer into the return frame.
    first = a.x if literal else a.x*a.w
    if inputs[k]*first != b.x and a.y == b.y:
        return tuple(-s if reverse else s for s in inputs)
    return tuple(inputs[(i-a.y) % 3] for i in range(3))


SURVEY = ("live", "fixed", "sham")


def settle(level, seed, reverse=True, order=0, *, literal=False, arm=None):
    if arm is not None and (arm not in SURVEY or literal or not reverse):
        raise ValueError("The return survey uses the corrected reversal service")
    launch = {}
    chart = network.levels()[level][0].across.tolist()
    tapes = [Random(f"Janus turn/{seed}/{i}") for i in range(len(chart))]

    def write(h, r, old, heard, neighbours):
        tape = tapes[h]

        def ask(i, p, q):
            u, _ = law.exact_pole(q, iter(lambda: tape.getrandbits(64), None))
            return law.service(level, h, neighbours[i], p, q, u)

        if not r:
            return (0, *(ask(i, network.pole(A, 1 if tape.getrandbits(1) else -1), A)
                         for i in range(3)))
        incoming = [heard[j][-3+chart[j].index(h)] for j in neighbours]
        slot = choose((odd(tuple(p.y for p in old[-3:])),
                       odd(tuple(p.y for p in incoming))))
        signs = tuple(p.w for p in incoming)
        away = tuple(ask(i, network.pole(A, s), B) for i, s in enumerate(signs))
        echo = tuple(ask(i, network.pole(B, p.w), A) for i, p in enumerate(away))
        k = slot % 3
        first, second = (k+1) % 3, (k+2) % 3
        invert = reverse
        if arm == "live" and r in (4, 5):
            invert = away[first].y < 0
        dest = steer(signs, away, echo, k, invert, literal)
        if arm is not None and r == 2:
            j = neighbours[0]
            reply = heard[j][1+chart[j].index(h)]
            launch[h] = 2 if reply.y > 0 else 3
        if arm in ("live", "fixed") and r == launch.get(h):
            mask = (away[first].y, echo[first].y, away[second].y)
            dest = tuple(x*y for x, y in zip(dest, mask, strict=True))
        sent = tuple(ask(i, network.pole(A, s), A) for i, s in enumerate(dest))
        return (1, *away, *echo, *sent)

    return settle_pages(level, order, write, receive)
