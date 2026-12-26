"""Recover the possible counts using only sign changes and signed directions."""

from functools import cache

from ...janus import network
from .. import search
from ..tail import passive, reader
from ..law import signed
from .rule import turn


def receive(books, group):
    # Direct reports arrive one position later. Cut off the receivers at ten.
    visible = {}
    for h in group:
        for i in range(10):
            entry = books[h][i]
            visible.setdefault(h, []).append(entry.reply)
    for h in group:
        for j, _ in books[h][1].received:
            reports = [dict(e.received)[j] for e in books[h][1:11]]
            if visible.setdefault(j, reports) != reports:
                raise ValueError("Conflicting direct reports")
    return {i: readings(words) for i, words in visible.items()}


def readings(words):
    def bit(word):
        return sum(p.x < 0 for p in word) % 2
    relative = tuple(bit(word) ^ bit(words[0]) for word in words)
    angles = tuple((signed(old[1]), signed(old[2]), signed(current[0]))
                   for old, current in zip(words, words[1:]))
    return relative, angles


def possible(a, p, outcome):
    return {m for m in range(5) if turn(a, p, m) != network.opp[outcome]}


def lifts(near, k):
    """Solve Lx=k with bit zero fixed. Adding the all-ones vector is invisible."""
    rows = search.responses(near, 1)[0]
    space = [0]
    basis = {}
    for j in range(1, len(near)):
        column, shift = rows[j], 1 << j
        while column:
            lead = column.bit_length()
            if lead not in basis:
                basis[lead] = column, shift
                break
            v, w = basis[lead]
            column ^= v
            shift ^= w
        if not column:
            space += [a ^ shift for a in space]
    origin = 0
    while k:
        v, w = basis[k.bit_length()]
        k ^= v
        origin ^= w
    return [origin ^ a for a in space]


def counts(near, rows, i, t):
    """Contact pattern if all opening products at this star agreed."""
    v = 0
    for bit, j in enumerate(near[i]):
        def delta(u):
            return rows[max(0, u)][i] ^ rows[max(0, u)][j]
        fire = delta(t) ^ ((delta(t-1) ^ delta(t-2)) & (delta(t-2) ^ delta(t-3)))
        v |= fire << bit
    return v


def edge(x, i, peer):
    return sum((((x >> i) ^ (x >> j)) & 1) << b for b, j in enumerate(peer))


@cache
def allowed(mask, subset):
    return sum(1 << v for v in range(8) if (v ^ mask).bit_count() in subset)


class Reader:
    def __init__(self, near, sample):
        self.near = near
        self.visible = set(sample)
        k = passive.expand(near, {h: s[0] for h, s in sample.items()})
        self.rows = reader.trace(near, k, None, 0)
        self.options = lifts(near, k)
        self.filters = {h: 255 for h in self.visible}
        self.masks = [[counts(near, self.rows, h, t) for t in range(len(self.rows)-1)]
                      for h in range(len(near))]

    def narrow(self, sample):
        for h, (y, angles) in sample.items():
            if y != tuple(col[h] for col in self.rows[:len(y)]):
                raise ValueError("Incompatible product history")
            for t, observation in enumerate(angles):
                subset = possible(*observation)
                self.filters[h] &= allowed(self.masks[h][t], frozenset(subset))
        self.options = [
            x for x in self.options
            if all(bits & (1 << edge(x, h, self.near[h])) for h, bits in self.filters.items())
        ]
        if not self.options:
            raise ValueError("No compatible opening")

    def predictions(self, h):
        patterns = {edge(x, h, self.near[h]) for x in self.options}
        return [{(v ^ m).bit_count() for v in patterns} for m in self.masks[h]]
