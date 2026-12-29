"""A home compares two inputs against the same local pole. Only signs leave."""

from math import isqrt
from pathlib import Path
from random import Random
from typing import NamedTuple

from . import network

HERE = Path(__file__).resolve().parent
RECORDS = HERE / "records"

# Nearest integer to 2^64 * (5 - sqrt(5))/40 for each off-axis pole.
# The irrational part is subtracted, hence the ceiling of its square root.
TOTAL = 1 << 64
OFF = (5 * TOTAL - isqrt(5 * TOTAL * TOTAL) - 1 + 20) // 40
ON = TOTAL // 2 - 5 * OFF


class Page(NamedTuple):
    x: int
    q: int
    y: int
    w: int


def aligned(q, u):
    return u in (q, network.opp[q])


def pole_at(q, ticket):
    """Fixed-grid control, not the exact sampling law."""
    if not 0 <= ticket < TOTAL:
        raise ValueError("Expected an unsigned 64-bit ticket")
    for u in network.ports:
        count = ON if aligned(q, u) else OFF
        if ticket < count:
            return u
        ticket -= count
    raise AssertionError("Incomplete pole distribution")


def weight(q, u):
    """Coefficients of 1 and sqrt(5), with common denominator 40."""
    return (-5, 5) if aligned(q, u) else (5, -1)


def exact_pole(q, words):
    """Refine one uniform interval until it lies within one exact pole bin."""
    size, ticket = 1, 0
    for blocks, word in enumerate(words, 1):
        if not 0 <= word < TOTAL:
            raise ValueError("Expected an unsigned 64-bit block")
        size *= TOTAL
        ticket = ticket * TOTAL + word
        a = b = 0
        for u in network.ports:
            i, j = weight(q, u)
            a, b = a + i, b + j
            root = isqrt(5 * (size * b) ** 2)
            floor_term = root if b >= 0 else -root - 1
            upper = (size * a + floor_term) // 40
            if ticket < upper:  # whole interval is below the upper cut
                return u, blocks
            if ticket == upper and (b != 0 or (size * a) % 40):
                break  # strict interior cut, need more bits
    raise ValueError("Coin prefix straddles a pole boundary")


def reports(p, q, u):
    return network.side(p, u), network.side(q, u)


def compare(x, y):
    return 1 if x == y else -1


def service(level, home, peer, p, q, u):
    """The two signs are actual pulses. The neighbour decides on reception."""
    send = network.transmit
    requested, _ = send(level, peer, home, (q, 1))
    x, y = reports(p, requested, u)
    first, a = send(level, home, peer, (requested, x))
    second, b = send(level, home, peer, (requested, y))
    returned, w = send(level, peer, home, (q, compare(a, b)))
    assert first == second == returned == q and (a, b, w) == (x, y, compare(x, y))
    return Page(a, q, b, w)


def relay(level, home, peer, page):
    x, q, y, w = page
    send = network.transmit
    i, a = send(level, home, peer, (q, x))
    j, b = send(level, home, peer, (q, y))
    k, c = send(level, home, peer, (q, w))
    assert i == j == k == q
    return Page(a, q, b, c)


def opening(n, seed, *, grid=False, block_counts=None):
    # Preserve the v1 stream labels and draw offsets for reproducible openings.
    def local(h, q, k):
        rng = Random(f"shared probe/{seed}/{h}/{k}")
        if grid:
            return q, pole_at(q, rng.getrandbits(64))
        u, blocks = exact_pole(q, iter(lambda: rng.getrandbits(64), None))
        if block_counts is not None:
            block_counts.append(blocks)
        return q, u

    return tuple(
        (p, tuple(local(h, q, k) for k, (q, _, _) in enumerate(slots)))
        for h, (p, slots) in enumerate(network.tape(n, seed))
    )


def run(level, start, order=0, half=None):
    if not __debug__:
        raise RuntimeError("Janus requires enabled consistency checks")
    return network.run(level, start, order, half, service=service, relay=relay)
