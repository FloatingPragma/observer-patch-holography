"""An endpoint reader for appointments chosen before the next answer."""

from collections import Counter
from functools import cache
import json

from ...janus import network
from ...janus_exchange.audit import check
from ..exact import Q
from . import elapsed, law


@cache
def component(p):
    return law.inner(law.direction(p), law.M)


@cache
def advance(p, k):
    """Mean sign after k excess positive reports, also valid for negative k."""
    if k == 0:
        return component(p)
    side = 1 if k > 0 else -1
    x = advance(p, k-side)
    return (x+side*law.D)/(1+side*x)


@cache
def weak(p, k):
    if k == 0:
        return Q(0)
    if abs(k) == 1:
        return Q(3)
    side = 1 if k > 0 else -1
    p_out = (1+side*advance(p, k-side))/2
    return (2*weak(p, k-side)+3-(1-p_out)*weak(p, k-2*side))/p_out


def value(packet):
    if packet.reply.request[1] > 0:
        return Q(-1)
    size, sign = packet.excess
    return weak(packet.origin_port[0], size*sign)


@cache
def tilt(p, q):
    v = law.transport(law.direction(p), True)
    return law.inner(v, law.direction(q))


@cache
def fraction(p, q, sharp_next):
    x = tilt(p, q)
    return (1-abs(x))/(1+x)/(2 if sharp_next else 1)


def selector(p, second, third):
    if second.reply.request[1] < 0:
        return Q()
    check(third.reply.request[1] < 0)
    q = network.pole(second.reply.page.q, second.reply.page.w)
    return fraction(p, q, third.reply.page.x > 0)


def prediction():
    return sum((1+tilt(1, p))*(1-abs(tilt(p, q))) for p in network.ports
               for q in network.ports)/384


def reduced(p, packet):
    page = packet.reply.page
    w = 1 if component(p) > 0 else -1
    if packet.reply.request[1] < 0:
        return Q(w*page.w), Q(), Q(packet.origin_port[1])
    return Q(), w*page.w*component(page.q), Q(-2*packet.origin_port[1])


class Reader:
    def __init__(self):
        self.bins = Counter()
        self.sums = [Q()]*6

    def observe(self, books, p, targets):
        second, third, fourth, eighth = targets
        # Two further turns from an even endpoint repeat the opening turns.
        sixth = elapsed.matching()[fourth][0]
        check(elapsed.matching()[sixth][0] == eighth)

        def at(arc, position):
            a, b = arc
            word = books[a][position].reply
            check(word == dict(books[b][position+1].received)[a])
            packet, = (r for r in word if r.reply.peer == b)
            return packet

        weight = selector(p, at(second, 3), at(third, 4))
        early = at(fourth, 5)
        self.bins[0, early.reply.request[1], early.excess[0]] += 1
        self.sums[0] += weight
        self.sums[1] += value(early)
        if weight > 0:
            late = at(sixth, 7)
            check(early.excess[0] == 1 and late.excess[0] <= 3)
            self.bins[1, late.reply.request[1], late.excess[0]] += 1
            self.sums[2] += weight*(value(late)-value(early))
            for i, (a, b) in enumerate(zip(reduced(p, early), reduced(p, late), strict=True), 3):
                self.sums[i] += weight*(b-a)

    def report(self, digest):
        return dict(sha256=digest, sums=[x.coefficients() for x in self.sums],
                    bins=[[a, b, k, v] for (a, b, k), v in sorted(self.bins.items())])


def collect():
    reader = Reader()
    original = elapsed.collect(reader)
    return original, reader.report(original["sha256"])


if __name__ == "__main__":
    print(json.dumps(collect()[1], indent=2))
