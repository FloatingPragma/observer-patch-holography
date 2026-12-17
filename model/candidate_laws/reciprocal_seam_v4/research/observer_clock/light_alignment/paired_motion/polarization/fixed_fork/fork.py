"""Four seats on a trivalent tree. Keep every electric term active."""

from itertools import combinations
from operator import index

import networkx as nx
import numpy as np
from scipy.linalg import expm

from .. import supply

UNIT = supply.dynamics.PHASE_DENOMINATOR
WORDS = tuple(combinations(range(4), 2))  # A, B, reference A, reference B
START = WORDS.index((0, 3))
FLAGS = np.array([[i in w for i in range(4)] for w in WORDS], int)
N = FLAGS[:, :2].sum(axis=1)


def capacity(limit):
    """Cover the neutral transfer bound with the field of a single excess lower."""
    if not np.isfinite(limit) or limit <= 0:
        raise ValueError("Check the neutral norm bound")
    links = int(np.ceil(limit*UNIT/9))
    return links, 9*links/UNIT


def partition():
    """Closest integer split of an incoming field of minus three. Name A first."""
    empty = range(-3, 1)
    a = min(empty, key=lambda x: x*x+(-3-x)**2)
    return a, -3-a


def reference(first):
    if first is None:
        return [supply.line(f, f)[:2] for f in partition()]
    if index(first) not in range(-3, 1):
        raise ValueError("Expected a complete partition of three thirds")
    return [(first,), (-3-first,)]


def gates(exchange, strength, sigma):
    """Two static relative phase settings. No diagonal occupation read."""
    if strength <= 0 or not 0 <= sigma <= strength:
        raise ValueError("Insufficient exchange strength")
    real = -sigma/strength
    phase = np.where(FLAGS[:, 0], real+1j*np.sqrt(1-real**2), 1.)
    positive = phase[:, None]*exchange*phase.conj()
    return strength*(np.eye(len(WORDS))-(positive+positive.conj())/2)


class Fork:
    """One bare stem and two opposed pairs of arms. Fixed total of two lowers."""

    def __init__(self, links, first):
        if index(links) < 1:
            raise ValueError("Empty trunk")
        self.trunk = [(i, i+1) for i in range(links)]
        self.zero = {}
        self.arms, self.seats = [], []
        tip = links
        branches = [(v,) for v in partition()]+reference(first)
        for j, values in enumerate(branches):
            chain = [links if j < 2 else 0]
            for f in values:
                tip += 1
                self.zero[chain[-1], tip] = f
                chain.append(tip)
            self.arms.append(list(zip(chain, chain[1:])))
            self.seats.append(tip)
        self.fixed = {}
        # Complete every exterior once. Later loads use the identical exterior.
        raw = self.readings(WORDS[START])
        stock = self.stocks(WORDS[START])
        field = supply.wires.ElectricField(raw, initial=raw)
        for i, current in field.divergence().items():
            missing = int(supply.CHARGE_THIRDS[stock.get(i, 0)]-current)
            for label in supply.frozen(missing):
                tip += 1
                self.zero[i, tip] = missing
                self.fixed[tip] = label
                missing += supply.CHARGE_THIRDS[label]
                i = tip
            if missing:
                raise ValueError("Incomplete exterior")
        self.graph = nx.Graph(self.readings(WORDS[START]).keys())
        if not nx.is_tree(self.graph) or max(dict(self.graph.degree()).values()) > 3:
            raise ValueError("Check the gateway tree")
        self.rows = [self.readings(w) for w in WORDS]
        self.parts = self.account()
        self.exchange = self.permutation(0, 1)
        self.withdraw = self.permutation(0, 2)
        self.add = self.permutation(1, 3)

    def stocks(self, word):
        return {**self.fixed, **{self.seats[i]: 5 for i in word}}

    def readings(self, word):
        row = dict(self.zero)
        row.update(dict.fromkeys(self.trunk, 3*(sum(j < 2 for j in word)-1)))
        for j in word:
            for e in self.arms[j]:
                row[e] += 3
        return row

    def account(self):
        def price(edges):
            return np.array([sum(r[k]**2 for k in edges) for r in self.rows])/UNIT

        a, b, c, d = self.arms
        parts = dict(terminal=price(a+b), source=price(c+d), trunk=price(self.trunk))
        rest = price(self.rows[0])-sum(parts.values())
        if np.ptp(rest) > 1e-12:
            raise ValueError("External work changed")
        self.background = rest[START]
        return parts

    def permutation(self, left, right):
        """Endpoints exchange by the palindrome of transpositions on the unique path."""
        route = nx.shortest_path(self.graph, self.seats[left], self.seats[right])
        steps = list(zip(route, route[1:]))
        result = np.zeros((len(WORDS), len(WORDS)))
        for j, w in enumerate(WORDS):
            stock = self.stocks(w)
            field = supply.wires.ElectricField(self.rows[j], initial=self.rows[j])
            for i, current in field.divergence().items():
                if supply.CHARGE_THIRDS[stock.get(i, 0)] != current:
                    raise ValueError("Missing reciprocal charge")
            for x, y in steps+steps[-2::-1]:
                term = supply.swap_term(stock.get(x, 0), stock.get(y, 0), field.read(x, y))
                stock[x], stock[y] = term.left, term.right
                field.apply_term(x, y, term)
                if field.read(y, x) != -term.flux:
                    raise ValueError("Opposite reading failed")
            word = tuple(i for i, x in enumerate(self.seats) if stock.get(x))
            k = WORDS.index(word)
            if self.stocks(word) != {i: x for i, x in stock.items() if x} or any(
                    field.read(*e) != f for e, f in self.rows[k].items()):
                raise ValueError("A path record survived the transfer")
            result[k, j] = 1
        if not np.array_equal(result @ result, np.eye(len(WORDS))):
            raise ValueError("Nonreversible contact")
        return result

    def terms(self, strength, sigma, shift=0.):
        """Permanent interactions, in phase units. Drop the fixed exterior only."""
        return {**{k: np.diag(v) for k, v in self.parts.items()},
                "holding": gates(self.exchange, strength, sigma),
                "offset": np.diag(shift*(N-1))}

    def native(self, stop):
        """Registered v4 routing along the same addition path. Hold A fixed."""
        path = nx.shortest_path(self.graph, self.seats[3], self.seats[1])
        edges = list(zip(path, path[1:]))
        initial = self.rows[START]
        field = supply.wires.ElectricField(initial, initial=initial)
        route = supply.dynamics.Sector(edges, {i: 5*int(i == path[0]) for i in path},
                                       [int(field.read(*k)) for k in edges])
        target = tuple(5*int(i == path[-1]) for i in route.owners)
        delivered = route.distribution(stop)[target]
        state = route.launch()
        # A separate favourable schedule gives each edge two consecutive visits.
        for i in range(len(edges)):
            state = expm(-2j*route._generator([i])) @ state
        return dict(edges=len(edges), at_stop=delivered,
                    forward=abs(state[route.words.index(target)])**2)

    def modes(self, strength, sigma, shift=0.):
        """Free blocks after subtracting the independent reference arms."""
        h = sum(self.terms(strength, sigma, shift).values())-np.diag(self.parts["source"])
        # One representative per AB occupancy. Keep the same reference for A and B.
        order = [WORDS.index(w) for w in ((2, 3), (0, 3), (1, 3), (0, 1))]
        return h[np.ix_(order, order)]
