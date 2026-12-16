"""Check the charge encoding of several forks and one price-free reference."""

from itertools import combinations

import networkx as nx
import numpy as np

from .. import supply
from ..paid_path.path import rule
from . import fork


class Spine:
    """Small exhaustive control. A single terminal word fixes every field and reserve."""

    def __init__(self, pairs, length):
        self.pairs = pairs
        self.length = length
        self.seats, self.arms, self.trunks = [], [], []
        self.edges = {}
        self.fixed = {}
        self.limit = {(i, i+1): 9*(1+min(i+1, pairs-i))**2 for i in range(pairs)}
        self.edges.update(dict.fromkeys(self.limit, 0))
        tip = pairs
        for i in range(pairs+1):
            hub = i
            trunk = []
            if i < pairs:
                for _ in range(length):
                    tip += 1
                    self.edges[hub, tip] = 0
                    trunk.append((hub, tip))
                    hub = tip
                self.trunks.append(trunk)
            arms = [(f,) for f in fork.partition()] if i < pairs else fork.reference(None)
            for branch in arms:
                path, current = [], hub
                for f in branch:
                    tip += 1
                    self.edges[current, tip] = f
                    path.append((current, tip))
                    current = tip
                self.seats.append(current)
                self.arms.append(path)
        # One occupied A at every fork and one occupied reference seat.
        launch = tuple(range(0, len(self.seats), 2))
        links, stocks, _ = self.word(launch)
        field = supply.wires.ElectricField(links, initial=links)
        for i, current in field.divergence().items():
            debt = int(supply.CHARGE_THIRDS[stocks.get(i, 0)]-current)
            for label in supply.frozen(debt):
                tip += 1
                self.edges[i, tip] = debt
                self.fixed[tip] = label
                debt += supply.CHARGE_THIRDS[label]
                i = tip
            if debt:
                raise ValueError("Unbalanced terminal")
        self.graph = nx.Graph(self.edges.keys())
        if not nx.is_tree(self.graph) or max(dict(self.graph.degree()).values()) > 3:
            raise ValueError("Check feed geometry")

    def word(self, seats):
        if len(set(seats)) != self.pairs+1 or len(seats) != self.pairs+1:
            raise ValueError("Include the two storage seats at fixed total inventory")
        stocks = dict(self.fixed)
        fields = dict(self.edges)
        for i in seats:
            stocks[self.seats[i]] = 5
            for key in self.arms[i]:
                fields[key] += 3
        imbalance = 0
        reserves = {}
        for i, trunk in enumerate(self.trunks):
            surplus = int(2*i in seats)+int(2*i+1 in seats)-1
            imbalance += surplus
            fields.update(dict.fromkeys(trunk, 3*surplus))
            edge = (i, i+1)
            fields[edge] = -3*imbalance
            reserves[edge] = self.limit[edge]-fields[edge]**2
        return fields, stocks, reserves

    def exchange(self, word, a, b):
        links, stocks, reserves = self.word(word)
        field = supply.wires.ElectricField(links, initial=links)
        route = nx.shortest_path(self.graph, self.seats[a], self.seats[b])
        steps = list(zip(route, route[1:]))
        for x, y in steps+steps[-2::-1]:
            edge = (min(x, y), max(x, y))
            pair = stocks.get(x, 0), stocks.get(y, 0)
            flux = field.read(x, y)
            if flux != int(flux):
                raise ValueError("Nonintegral field")
            if edge in reserves:
                out = rule.exchange(*pair, int(flux), reserves[edge])
                if not out.admitted:
                    raise ValueError("Insufficient transit credit")
                reserves[edge] = out.reserve
                term = out.term
            else:
                term = supply.swap_term(*pair, flux)
            stocks[x], stocks[y] = term.left, term.right
            field.apply_term(x, y, term)
            if field.read(y, x) != -term.flux:
                raise ValueError("A reciprocal write is missing")
        other = tuple(sorted(b if j == a else a if j == b else j for j in word))
        target, expected, balances = self.word(other)
        if expected != {i: x for i, x in stocks.items() if x} or balances != reserves:
            raise ValueError("A charge or reserve identified the route")
        if any(field.read(*k) != v for k, v in target.items()):
            raise ValueError("Electric route record remained")

    def audit(self):
        baselines = set()
        count = moves = 0
        for w in combinations(range(len(self.seats)), self.pairs+1):
            links, stocks, reserves = self.word(w)
            field = supply.wires.ElectricField(links, initial=links)
            for i, current in field.divergence().items():
                if supply.CHARGE_THIRDS[stocks.get(i, 0)] != current:
                    raise ValueError("A charge is missing from its cut")
            electricity = sum(x*x for x in links.values())+sum(reserves.values())
            arms = sum(supply.bill(fork.partition()[i % 2]) for i in w if i < 2*self.pairs)
            holding = 9*self.length*sum((2*i in w) != (2*i+1 in w) for i in range(self.pairs))
            baselines.add(electricity+holding-arms)
            count += 1
            for i in range(len(self.seats)-1):
                self.exchange(w, i, i+1)
                moves += 1
        if len(baselines) != 1:
            raise ValueError("Residual inventory interaction")
        return dict(words=count, exchanges=moves, baseline=baselines.pop(),
                    credit=sum(self.limit.values()), vertices=len(self.graph))
