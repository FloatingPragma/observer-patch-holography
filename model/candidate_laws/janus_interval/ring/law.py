"""Two local relays, then balance at each of a home's three corners."""

from fractions import Fraction
from typing import NamedTuple

from ...janus import network
from ...janus_carry.law import receive
from ...janus_exchange.law import settle_pages
from ..turn import rule


class Packet(NamedTuple):
    word: tuple
    pulses: bytes


def relay(level, h, j, packet):
    word = receive(level, h, j, packet.word)
    data = bytearray()
    for b in packet.pulses:
        q, sign = network.transmit(level, h, j, (b % 12, 1 if b < 12 else -1))
        data.append(q + 12*(sign < 0))
    return Packet(word, bytes(data))


def pack(pairs, power):
    """One sign per base-twelve digit. Use the same width for either operation."""
    # Allow for the two bounded external inputs. Widths through power four agree.
    bound = 2*45**power
    data = bytearray()
    for pair in pairs:
        for x in pair:
            assert abs(x) <= bound
            place = 1
            while place <= bound:
                data.append((abs(x)//place) % 12 + 12*(x < 0))
                place *= 12
    return bytes(data)


def unpack(data):
    width, tail = divmod(len(data), 6)
    if not width or tail or max(data) >= 24:
        raise ValueError("Invalid corner message")

    def read(i):
        row = data[width*i:width*(i+1)]
        sign = row[0] // 12
        if any(b//12 != sign for b in row):
            raise ValueError("Inconsistent signs")
        return (1-2*sign)*sum(b % 12 * 12**j for j, b in enumerate(row))

    return tuple((read(i), read(i+1)) for i in (0, 2, 4))


def wiring(near, h):
    """Only the reverse slots and valences go to the local apparatus."""
    back = {j: near[j].index(h) for j in near[h]}
    sizes = []
    for j in near[h]:
        a, b = h, j
        for n in range(1, 7):
            a, b = b, near[b][(near[b].index(a)+1) % 3]
            if (a, b) == (h, j):
                break
        if (a, b) != (h, j) or n not in (5, 6):
            raise ValueError("Expected five or six homes on the ring")
        sizes.append(n)
    return back, sizes


def extend(near, back, heard):
    """The next value from each side, in the author's own cyclic frame."""
    rows = {j: unpack(p.pulses) for j, p in heard.items()}
    return tuple((rows[near[k-1]][back[near[k-1]]][0],
                  rows[j][(back[j]+1) % 3][1]) for k, j in enumerate(near))


def split(bins, addition):
    """Keep distinct local balance bins. Zero receives this comparison as well."""
    updated = [Fraction()]*(len(bins)+2)
    for k, x in enumerate(bins):
        updated[k] += x/2
        updated[k+2] += x/2
    updated[len(updated)//2] += addition
    return updated


class Corners:
    def __init__(self, back, sizes, reflect, memory, drive):
        self.back = back
        self.sizes = sizes
        self.reflect = reflect
        self.drive = drive
        self.bins = [[Fraction()] for _ in sizes] if memory else None

    def send(self, t, old, heard, near):
        if t == 1:
            self.first = old, heard
            return b"", 0
        if t == 2:
            home, others = self.first
            right = [network.side(a.q, b.q) for a, b in zip(home.word, old.word, strict=True)]
            left = [network.side(others[j].word[k].q, heard[j].word[k].q)
                    for j, k in ((j, self.back[j]) for j in near)]
            self.inner = tuple((left[k-1], right[k]) for k in range(3))
            return pack(self.inner, 0), 0

        change = self.drive(t, old, heard) if self.drive else {}
        outer = extend(near, self.back, heard)
        if t % 2:
            self.middle = outer
            return pack(outer, (t-3)//2), 0

        # On a pentagon the two paths reach the same last edge.
        sums = []
        for k, n in enumerate(self.sizes):
            a, b = outer[k]
            assert n == 6 or a == b
            sums.append(sum(self.inner[k])+sum(self.middle[k])+a+(b if n == 6 else 0))
        difference = sums[0]*self.sizes[1] - sums[1]*self.sizes[0]
        if self.bins is not None:
            for k, n in enumerate(self.sizes):
                self.bins[k] = split(self.bins[k], Fraction(sums[k], n*15**((t-4)//2)))
            center = len(self.bins[0])//2
            difference = self.bins[0][center] - self.bins[1][center]

        def send_back(k, side):
            k %= 3
            x = self.inner[k][side]
            if self.reflect:
                added = change.get((k, side), 0)*15**((t-2)//2)
                return (30//self.sizes[k])*sums[k] - 15*x + added
            return 15*x

        # Both endpoints of the seam already have both totals.
        self.inner = tuple((send_back(k-1, 1), send_back((k+1) % 3, 0)) for k in range(3))
        return pack(self.inner, (t-2)//2), (difference > 0) - (difference < 0)


def settle(level, seed, *, reflect=True, memory=False, order=None, drives=None):
    near = network.levels()[level][0].across.tolist()
    if drives and not reflect:
        raise ValueError("The controller requires reflection")
    cells = [Corners(*wiring(near, h), reflect, memory, (drives or {}).get(h))
             for h in range(len(near))]
    author = rule.writer(level, seed, None, "shared")

    def write(h, t, old, heard, peers):
        data, offset = cells[h].send(t, old, heard, peers) if t else (b"", 0)
        word = author(h, t, old.word if old else None, {j: p.word for j, p in heard.items()},
                      peers, offset)
        return Packet(word, data)

    return settle_pages(level, seed % 3 if order is None else order, write, relay)
