"""Finite Hinge Votes journals. Each activation needs only three preceding pages."""

from collections import deque
from dataclasses import dataclass
from math import prod

import numpy as np
from flint import fmpq as Q

from ..hinge import law
from ..hinge_ratio.kernel import scatter
from . import native_hand as hand

BITS = 128
UNIT = 1 << BITS


def tag(words):
    return prod(1 if x > 0 else -1 for x in words[:3])


def initial(s, chart, opening):
    """Use the calibrated port readings on entry and on the repaired pages."""
    op = hand.pages(s, chart, opening)
    votes = law.votes(s, op)
    signs, _, _ = law.settle_one_by_one(s, op)
    signs = hand.pages(s, chart, signs)
    q = 2 + (votes[s.homes] < 0)
    first = []
    for h in range(s.n_homes):

        def incoming(i, k):
            j, t = s.across[h, k], s.back[h, k]
            return int(signs[j, t] * q[j, (t + k + 1 - i) % 3])

        first.append(tuple(incoming(i, k) for i in range(3) for k in range(3)))
    return first


@dataclass(frozen=True)
class Page:
    # Each delivery is (slot, origin, unchanged report). No worker coordinates.
    arrivals: tuple
    dial: tuple
    wave: tuple


def send(first, wave, memory):
    """Local scattering from the public first reading and this receiver's memory."""
    q = [abs(first[4 * i]) for i in range(3)]
    x = [list(wave[3 * i : 3 * i + 3]) + list(memory[i]) for i in range(3)]
    y = scatter(x, 5 * sum(a * a for a in q) * UNIT**2)
    y = [[int((v + Q(1, 2)).floor()) for v in row] for row in y]
    out = tuple(
        tuple((-1 if first[k] > 0 else 1) * row[k] for row in y) for k in range(3)
    )
    keep = tuple((-y[(i + 1) % 3][4], y[(i - 1) % 3][3]) for i in range(3))
    return out, keep


class Receiver:
    def __init__(self, h, chart, first):
        self.home = h
        self.chart = chart
        self.known = {h: first}
        self.hand = np.eye(13)[12]
        wave = tuple(a * UNIT for a in first)
        self.book = [Page(((3, h, first),), hand.dial(self.hand), wave)]
        q = [abs(first[4 * i]) * UNIT for i in range(3)]
        self.keep = tuple((-q[(i + 1) % 3], q[(i - 1) % 3]) for i in range(3))
        self.sealed = False

    def issue(self, s):
        page = self.book[-1]
        outgoing, self.keep = send(self.known[self.home], page.wave, self.keep)
        for k, j in enumerate(s.across[self.home]):
            t = int(s.back[self.home, k])
            column = tuple(outgoing[k][(t + k + 1 - i) % 3] for i in range(3))
            yield int(j), t, (page.arrivals, column)

    def advance(self, inbox, *, tick=True):
        fresh = []
        for k in range(3):
            for _, origin, words in inbox[k][0]:
                if origin in self.known:
                    if self.known[origin] != words:
                        raise ValueError("Disagreement on a copied report")
                else:
                    self.known[origin] = words
                    fresh.append((k, origin, words))
        if not fresh:
            self.sealed = True
            return
        if callable(tick):
            tick = tick(self.home, len(self.book))
        if tick:
            self.hand = hand.pulse() @ self.hand
        for k, _, words in fresh:
            self.hand = hand.pulse(self.chart[k], tag(words)) @ self.hand
        wave = tuple(inbox[k][1][i] for i in range(3) for k in range(3))
        self.book.append(Page(tuple(fresh), hand.dial(self.hand), wave))


def settle(s, opening, *, reverse=False, tick=True):
    """Messages wait for all slots. A tick control may gate the free turn
    by home and new local version. It receives no report or worker order.
    """
    _, chart = hand.ports(s)
    observers = [
        Receiver(h, chart[h], words)
        for h, words in enumerate(initial(s, chart, opening))
    ]
    pending = {}
    ready = deque()
    active = set(range(len(observers)))

    # An empty frontier after the last productive version acts as a seal.
    def emit(obs):
        if obs.sealed:
            for k, j in enumerate(s.across[obs.home]):
                ready.append(
                    (len(obs.book), int(j), int(s.back[obs.home, k]), ((), ()))
                )
        else:
            for j, k, message in obs.issue(s):
                ready.append((len(obs.book) - 1, j, k, message))

    for obs in observers:
        emit(obs)
    while ready:
        t, h, k, msg = ready.popleft() if reverse else ready.pop()
        if h not in active:
            continue
        inbox = pending.setdefault((h, t), {})
        inbox[k] = msg
        obs = observers[h]
        while len(pending.get((h, len(obs.book) - 1), {})) == 3:
            obs.advance(pending.pop((h, len(obs.book) - 1)), tick=tick)
            emit(obs)
            if obs.sealed:
                active.remove(h)
                break
    if active:
        raise ValueError("Delivery closed with unfinished receivers")
    return [tuple(o.book) for o in observers]
