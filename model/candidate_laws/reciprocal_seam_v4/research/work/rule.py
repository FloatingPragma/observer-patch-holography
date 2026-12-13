"""Attach a reversible work transfer to each completed electric write."""

from dataclasses import dataclass
from operator import index

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ....reciprocal_seam.electric import LinkTerm, repair_terms, swap_term


@dataclass(frozen=True)
class Output:
    term: LinkTerm
    reserve: int
    admitted: bool


def _lift(left, right, f, b, terms):
    """One neutral register at an endpoint. Do not select affordable arms."""
    f, b = index(f), index(b)
    if b < 0:
        raise ValueError("Negative initial reserve")
    out = tuple(Output(t, b + f * f - index(t.flux) ** 2, True) for t in terms)
    if any(x.reserve < 0 for x in out):
        return (Output(LinkTerm(left, right, f, 1, None, f), b, False),)
    return out


def repair(left, right, f, b):
    return _lift(left, right, f, b, repair_terms(left, right, f))


def exchange(left, right, f, b):
    if not (0 <= left <= 5 and 0 <= right <= 5):
        raise ValueError("Only singles and vacancies can be released")
    return _lift(left, right, f, b, (swap_term(left, right, f),))[0]


class Orbit:
    """Three holders share a single reserve at 16, each contact involves 16.

    Work in one eigenspace of 18W. The tree fixes both fields given the
    stocks and exterior. In this eigenspace only, they fix the reserve too.
    """

    edges = ((16, 12), (0, 16))

    def __init__(self, word, fields, b):
        if index(b) < 0:
            raise ValueError("Negative initial reserve")
        site = dict(zip((0, 12, 16), word, strict=True))
        s = Sector(self.edges, site, fields)
        self.total = sum(f * f for f in s.fluxes[0]) + b
        allowed = [
            k
            for k, pair in enumerate(s.fluxes)
            if sum(f * f for f in pair) <= self.total
        ]
        self.words = tuple(s.words[k] for k in allowed)
        self.fields = tuple(s.fluxes[k] for k in allowed)
        self.reserve = np.array(
            [self.total - sum(f * f for f in pair) for pair in self.fields]
        )
        self.swaps = tuple(self._permutation(edge) for edge in range(2))

    def _permutation(self, edge):
        i, j = ((2, 1), (0, 2))[edge]
        cols = []
        for k, (word, fields) in enumerate(zip(self.words, self.fields, strict=True)):
            out = exchange(word[i], word[j], fields[edge], self.reserve[k])
            dest = list(word)
            dest[i], dest[j] = out.term.left, out.term.right
            t = self.words.index(tuple(dest))
            pair = list(fields)
            pair[edge] = out.term.flux
            if self.fields[t] != tuple(pair) or self.reserve[t] != out.reserve:
                raise ArithmeticError("The two endpoints disagree on the payment")
            cols.append(t)
        p = np.eye(len(cols))[:, cols]
        if not np.array_equal(p @ p, np.eye(len(cols))):
            raise ArithmeticError("The paid swap did not reverse")
        return p

    def gate(self, edge):
        n = len(self.words)
        h = np.eye(n) * (self.total / PHASE_DENOMINATOR)
        return expm(-1j * (h + RATE * (np.eye(n) - self.swaps[edge])))

    def record(self, k):
        a, b = self.fields[k]
        return dict(
            stock_0_12_16=list(self.words[k]),
            A_16_12=[a, -a],
            B_0_16=[b, -b],
            reserve_16=int(self.reserve[k]),
        )

    def occupied_swap(self):
        """Read loads only, then compare the two occupied ports including payment."""
        cols = []
        a, b = self.swaps
        for k, w in enumerate(self.words):
            p = {0: a, 12: b, 16: a @ b @ a}[(0, 12, 16)[w.index(0)]]
            v = p[:, k]
            if self.words[int(v.argmax())] != tuple(9 - x if x else 0 for x in w):
                raise ValueError("The analyser failed to exchange both weak labels")
            cols.append(v)
        return np.stack(cols, axis=1)
