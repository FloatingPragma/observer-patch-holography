"""An alternative signal read from the relative orientations of successive questions."""

from math import prod

from ...janus import network
from ...janus_carry.law import field
from . import rule


def parity(old, current):
    return prod(network.side(a.q, b.q) for a, b in zip(old, current, strict=True))


def choose(old, settings, value):
    sign = prod(network.side(a.q, q) for a, (q, _) in zip(old, settings, strict=True))
    q, u = settings[0]
    return ((network.pole(q, sign*value), u), *settings[1:])


class Instrument:
    """One local memory per observer. No access to another book or future page."""

    def __init__(self, send=False, wait=None, start=4):
        self.start = start
        self.send = send
        self.wait = wait
        self.trigger = None
        self.last = None
        self.memory = {}

    def prepare(self, t, old, heard, settings, product):
        local = field(old)
        if self.last is None:
            self.last = old, heard, local
        prior, reports, earlier = self.last
        current = local * parity(prior, old)
        incoming = {j: parity(reports[j], word) for j, word in heard.items()}
        if self.trigger is None and -1 in incoming.values():
            self.trigger = t
        updated = earlier
        for j, word in heard.items():
            if rule.reverse(self.memory, j, current != field(word)*incoming[j]):
                updated *= -1
        self.last = old, heard, current
        emit = self.send and t == self.start
        if self.wait is not None and self.trigger is not None and t == self.trigger+self.wait:
            emit = True
        return choose(old, settings, product * (-updated if emit else updated))
