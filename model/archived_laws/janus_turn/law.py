"""Janus Turn with local pages, exact coin cuts and three ready orders."""

from math import isqrt, prod
from random import Random

from ..janus import law as janus, network
from ..janus_exchange.law import settle_pages

SIZE = 1 << 64


def phase(center, p):
    """Decagon index in the A1 ring. Opposite ports differ by five."""
    h = network.side(center, p)
    i = network.frames.R[center].index(network.pole(p, h))
    return (2*i + (5 if h < 0 else 0)) % 10


def orientation(a, b, c):
    """Sign of the determinant in the port convention det(0,1,4) > 0."""
    if janus.aligned(a, b) or janus.aligned(a, c):
        return 0
    diff = (phase(a, c) - phase(a, b)) % 10
    # The Lean link at port zero goes from 1 to the opposite of 4.
    return 0 if diff % 5 == 0 else 1 if diff > 5 else -1


def below(ticket, a, b, divisor):
    """Compare the full ticket interval with (a + b sqrt(5))/divisor."""
    root = isqrt(5 * (b*SIZE)**2)
    cut = (a*SIZE + (root if b >= 0 else -root-1)) // divisor
    if b and ticket == cut:
        raise ArithmeticError("Unresolved 64-bit draw")
    return ticket < cut


def tilt(draw, angle):
    # Probability (1 + cos(angle * pi/5))/2.
    a, b = ((8, 0), (5, 1), (3, 1), (5, -1), (3, -1), (0, 0))[min(angle, 10-angle)]
    return 1 if below(draw, a, b, 8) else -1


def direction(page):
    return network.pole(page.q, page.w)


def service(level, h, peer, q, y, w):
    """Two signed pulses. The requesting home compares them and returns the verdict."""
    send = network.transmit
    request, _ = send(level, peer, h, (q, 1))
    first, a = send(level, h, peer, (request, y*w))
    second, b = send(level, h, peer, (request, y))
    returned, result = send(level, peer, h, (q, janus.compare(a, b)))
    assert request == first == second == returned == q and result == w
    return janus.Page(a, q, b, result)


def bit(rng):
    return 1 if rng.getrandbits(1) else -1


def compare(rng, m, prior, hand):
    """Use a fixed ticket layout on aligned and oblique settings alike."""
    q = rng.randrange(12)
    coin = rng.getrandbits(32)
    y = 1 if coin >> 31 else -1
    branch = rng.getrandbits(64)
    fair = bit(rng)
    draw = rng.getrandbits(64)
    if janus.aligned(m, q) or not below(branch, 10, -2, 10):
        return (q, y, network.side(m, q)), False
    if below(branch, 5, -1, 10):
        return (q, y, fair), True
    if prior is None:
        w = 1 if draw < SIZE//2 else -1
    else:
        if hand == 2:
            hand = 1 if coin & (1 << 30) else -1
        # The positive fifth-turn runs opposite to the A1 link order.
        angle = (phase(m, q) - phase(m, prior) + 2*hand) % 10
        w = tilt(draw, angle)
    return (q, y, w), False


def receive(level, j, h, word):
    delta, *pages = word
    return (delta, *(janus.relay(level, j, h, page) for page in pages))


def active(word, slot):
    return word[slot+1] if not word[0] else word[2+2*((slot+word[0]) % 3)]


def settle(level, seed, hand=1, flip=-1, route="vote", order=0):
    """Return all versioned books. No home consults another home's private tape."""
    if hand not in (-1, 0, 1, 2) or route not in ("vote", "det", "fixed"):
        raise ValueError("Invalid hand or route")
    near = network.levels()[level][0].across.tolist()
    if not -1 <= flip < 3*len(near):
        raise ValueError("Unknown opening")
    streams = [Random(f"Janus turn/{seed}/{h}") for h in range(len(near))]
    votes = {}

    def write(h, r, old, heard, neighbours):
        rng = streams[h]
        if not r:
            pages = []
            for i, peer in enumerate(neighbours):
                q, w, y = rng.randrange(12), bit(rng), bit(rng)
                pages.append(service(level, h, peer, q, y, -w if 3*h+i == flip else w))
            return (0, *pages)
        incoming = [active(heard[j], near[j].index(h)) for j in neighbours]
        signals = list(map(direction, incoming))
        if route == "fixed":
            delta = 1
        elif route == "vote" and r > 1:
            delta = votes[h]
        else:
            delta = orientation(*signals) or prod(x.y for x in incoming)
        pages, vote = [], 0
        for i, p in enumerate(signals):
            reply, flag = compare(rng, p, None, hand)
            a = service(level, h, neighbours[(i+delta) % 3], *reply)
            reply, _ = compare(rng, direction(a), p if flag and hand else None, hand)
            b = service(level, h, neighbours[(i-delta) % 3], *reply)
            pages.extend((a, b))
            vote += orientation(direction(b), direction(a), p) or b.y
        votes[h] = 1 if vote > 0 else -1
        return (delta, *pages)

    return settle_pages(level, order, write, receive)


def encode(word):
    if word is None:
        return None
    return [word[0], *((q << 3) | ((w > 0) << 2) | ((y > 0) << 1) | (x > 0)
                       for x, q, y, w in word[1:])]


def record(level, books):
    """Canonical representation for comparison with the Collider extension."""
    near = network.levels()[level][0].across.tolist()
    data = []
    for h, book in enumerate(books):
        local = []
        for i, entry in enumerate(book):
            assert entry.tick == i
            assert [j for j, _ in entry.received] == (near[h] if i else [])
            local.append([encode(entry.reply), [encode(x) for _, x in entry.received],
                          [[j, encode(x)] for j, x in entry.new]])
        data.append(local)
    return dict(near=near, books=data)
