"""Direct electric accounts on the final links of a reversible occupied array."""

from itertools import product

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import ElectricField, swap_term
from ...dynamics import PHASE_DENOMINATOR, Sector
from ..turn_pairs.wires import Array


def biases(f, reverse=True):
    return f, -3-f if reverse else f


def prices(f, label=5, reverse=True):
    """Both unused tails are present. Only a terminal tip has crossed the last cut."""
    rows = []
    for field in biases(f, reverse):
        s = Sector([(0, 1)], {0: label, 1: 0}, [field])
        rows.append(s.electric-s.electric[0])
    return np.concatenate(rows)


def run(word, f, label=5):
    """Home and tip of each sign and one parked donor. Retain the full route."""
    if len(word) != 5 or label not in (4, 5):
        raise ValueError("Book two pairs of terminals and a store with one type of stock")
    array = Array(len(word))
    seats = list(array.readers)
    tails = {}
    for j, field in zip((1, 3), biases(f), strict=True):
        seats[j] = ("tip", j)
        tails[array.readers[j], seats[j]] = field
    edges = [*array.links, *tails]
    if max(dict(nx.Graph(edges).degree()).values()) > 3:
        raise ValueError("A terminal needs another gateway")
    initial = {edge: v for pair in array.paths.values()
               for edge, v in zip(pair, (-1, -2), strict=True)}
    initial.update(tails)
    field = ElectricField(edges, initial=initial)
    before = field.divergence()
    hot = set(array.donors[:sum(word)])
    route = [e for k in array.selected(word) for e in array.paths[k]]
    route.extend(e for j, e in zip((1, 3), tails, strict=True) if word[j])
    steps = []

    def step(a, b):
        if a not in hot or b in hot:
            raise ValueError("Unoccupied source or no vacancy")
        k = field.read(a, b)
        term = swap_term(label, 0, k)
        field.apply_term(a, b, term)
        hot.remove(a)
        hot.add(b)
        if term.flux != -field.read(b, a):
            raise ValueError("Missing opposite electric copy")
        steps.append(int(term.flux**2-k**2))

    for edge in route:
        step(*edge)
    after = field.divergence()
    q = -3 if label == 5 else 0
    cuts = [int(after[s]-before[s]) for s in seats]
    if hot != {s for j, s in enumerate(seats) if word[j]}:
        raise ValueError("Wrong set of occupied terminals")
    for s, value in after.items():
        if value-before[s] != q*(int(s in hot)-int(s in array.donors[:sum(word)])):
            raise ValueError("A boundary changed")
    bill = sum(int(field.read(*e))**2 for e in edges)
    excess = bill-sum(v*v for v in initial.values())
    if excess != sum(steps):
        raise ValueError("An unpriced move")
    for a, b in reversed(route):
        step(b, a)
    if (hot != set(array.donors[:sum(word)]) or sum(steps)
            or any(field.read(*e) != initial.get(e, 0) for e in edges)):
        raise ValueError("A reversal left a current")
    return dict(word=word, cuts=cuts, squares=bill, excess=excess, peak=max(np.cumsum([0, *steps])).item(),
                edges=len(edges), moves=len(route))


def census(f, label=5):
    records = [run(word, f, label) for word in product((0, 1), repeat=5)]
    for row in records:
        expected = np.dot(row["word"][:4], prices(f, label))
        if abs(row["excess"]/PHASE_DENOMINATOR-expected) > 1e-12:
            raise ValueError("The direct and routed fields disagree")
    return dict(field=f, label=label, words=records)
