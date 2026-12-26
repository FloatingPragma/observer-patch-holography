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


def pack(pairs, power, prime=False):
    """One sign per base-twelve digit. Use the same width for either operation."""
    # Allow for the two bounded external inputs. Widths through power four agree.
    bound = 2*45**power
    if prime:
        bound = 6*45**power if power else 9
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


def paired(page, inward, outward):
    """Signed digit for the two directed preparations meeting on one seam."""
    return outward*(5+(3*inward+4*page.x+page.w)//2)


def combine(inner, data, sizes):
    """Reflect the incoming list forwards and the outgoing list backwards, once."""
    forward = [(30//n)*sum(abs(v)-5 for v in row) for row, n in zip(data, sizes, strict=True)]
    reverse = [(30//n)*sum(1 if v > 0 else -1 for v in row)
               for row, n in zip(data, sizes, strict=True)]

    def entry(i, side):
        j = (i+(1 if side else -1)) % 3
        outgoing = abs(inner[j][1-side])-5
        incoming = 1 if inner[i][side] > 0 else -1
        return forward[j]-15*outgoing+reverse[i]-15*incoming

    return tuple((entry(k, 0), entry(k, 1)) for k in range(3))


class Corners:
    def __init__(self, back, sizes, reflect, memory, drive, prime):
        self.back = back
        self.sizes = sizes
        self.reflect = reflect
        self.drive = drive
        self.prime = prime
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
            if self.prime:
                pairs = [(paired(others[j].word[self.back[j]], left[k], right[k]),
                          paired(home.word[k], right[k], left[k])) for k, j in enumerate(near)]
                self.inner = tuple((pairs[k-1][0], pairs[k][1]) for k in range(3))
            else:
                self.inner = tuple((left[k-1], right[k]) for k in range(3))
            return pack(self.inner, 0, self.prime), 0

        change = self.drive(t, old, heard) if self.drive else {}
        outer = extend(near, self.back, heard)
        if t % 2:
            self.middle = outer
            return pack(outer, (t-3)//2, self.prime), 0

        # On a pentagon the two paths reach the same last edge.
        data = []
        for k, n in enumerate(self.sizes):
            a, b = outer[k]
            assert n == 6 or a == b
            data.append((self.inner[k]+self.middle[k]+outer[k])[:n])
        if self.prime and t == 4:
            if change:
                raise ValueError("Preparation must precede the intervention")
            self.inner = combine(self.inner, data, self.sizes)
            return pack(self.inner, 1, True), 0
        sums = list(map(sum, data))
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
                added = change.get((k, side), 0)*(3 if self.prime else 1)*15**((t-2)//2)
                return (30//self.sizes[k])*sums[k] - 15*x + added
            return 15*x

        # Both endpoints of the seam already have both totals.
        self.inner = tuple((send_back(k-1, 1), send_back((k+1) % 3, 0)) for k in range(3))
        return pack(self.inner, (t-2)//2, self.prime), (difference > 0) - (difference < 0)


def settle(level, seed, *, reflect=True, memory=False, order=None, drives=None, prime=False):
    near = network.levels()[level][0].across.tolist()
    if drives and not reflect:
        raise ValueError("The controller requires reflection")
    if prime and (not reflect or memory):
        raise ValueError("The paired preparation uses unfiltered reflection")
    cells = [Corners(*wiring(near, h), reflect, memory, (drives or {}).get(h), prime)
             for h in range(len(near))]
    author = rule.writer(level, seed, None, "shared")

    def write(h, t, old, heard, peers):
        data, offset = cells[h].send(t, old, heard, peers) if t else (b"", 0)
        word = author(h, t, old.word if old else None, {j: p.word for j, p in heard.items()},
                      peers, offset)
        return Packet(word, data)

    return settle_pages(level, seed % 3 if order is None else order, write, relay)
