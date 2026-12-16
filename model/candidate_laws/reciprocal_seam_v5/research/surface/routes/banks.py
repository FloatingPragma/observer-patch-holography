"""Two terminal readers on fresh, externally serviced copies of recorded contacts."""

from collections import deque
from functools import lru_cache
from itertools import pairwise
from math import isclose, pi, sin, sqrt

import networkx as nx
import numpy as np

from .... import dynamics as law
from . import chart

SIGNS = np.vstack((1-2*np.eye(3, dtype=int), np.ones(3, dtype=int)))
EXPOSURE = 33


def central():
    """All simple deliveries reachable from C. A decline cannot be an active link."""
    graph = nx.Graph()
    slots = {}
    for entry in chart.inputs()[1]:
        if entry["flux"] is None:
            continue
        i, j = entry["owners"]
        s, r = entry["slots"]
        graph.add_edge(i, j)
        slots[i, j], slots[j, i] = (s, r), (r, s)
    for endpoint in sorted(nx.node_connected_component(graph, chart.C)-{chart.C}):
        for path in nx.all_simple_paths(graph, chart.C, endpoint):
            contacts = [slots[step] for step in pairwise(path)]
            angle = 0
            marks = []
            for k, (s, r) in enumerate(contacts):
                marks.append((-1)**k*(1+(angle+s) % 3))
                angle = (angle+s-r) % 3
            if tuple(integral(marks)) != chart.trace(contacts)[0]:
                raise ArithmeticError("Inconsistent edge tally")
            yield endpoint, marks


def distant():
    """In the other extract take the last three reached by breadth first search."""
    names, links, parity = chart.screen_patch.read()
    start = int(np.searchsorted(names, chart.C))
    if names[start] != chart.C or parity[start]:
        raise ArithmeticError("Wrong pilot")
    parent = {start: None}
    queue = deque([start])
    while queue:
        i = queue.popleft()
        for axis, j in enumerate(links[i]):
            if j >= 0 and j not in parent:
                # The stored columns are in the port order (3,1,10) at C.
                parent[j] = i, (1-2*int(parity[i]))*(1+(axis+1) % 3)
                queue.append(j)
    for end in list(parent)[-3:]:
        marks, i = [], end
        while i != start:
            i, mark = parent[i]
            marks.append(mark)
        yield int(names[end]), marks[::-1]


def integral(marks):
    return sum((np.sign(m)*np.eye(3, dtype=int)[abs(m)-1] for m in marks),
               start=np.zeros(3, dtype=int))


def preloads(marks):
    """The two sides agree on signs in the outward orientation, once per link."""
    m = np.asarray(marks, dtype=int)
    if m.ndim != 1 or not m.size or not np.all((abs(m) >= 1) & (abs(m) <= 3)):
        raise ValueError("Invalid signed contact")
    return 3*np.sign(m)*SIGNS[:, abs(m)-1]


@lru_cache(maxsize=None)
def offer(tag, field, back=False):
    """One sharp primary offer, including its failure, on an isolated copy."""
    before = (0, tag) if back else (tag, 0)
    outcomes = law.write(*before, field)
    change = -law.Q[tag]*(-1 if back else 1)
    moved = 0
    for term in outcomes:
        stock = term.left, term.right
        if stock == before[::-1] and term.flux == field+change:
            moved += abs(term.amplitude)**2
            price = law.price(term)
        elif stock != before or term.flux != field or law.price(term):
            raise ArithmeticError("Failure did not leave the preparation intact")
    if not isclose(moved, .5) or not isclose(sum(abs(t.amplitude)**2 for t in outcomes), 1):
        raise ArithmeticError("Unexpected primary probabilities")
    return field+change, price


def bill(marks, tag=5):
    """Twice the signed outward work and twice all positive field changes, both ways."""
    costs, supplied = [], []
    for row in preloads(marks):
        side, budget = [], []
        for polarity in (1, -1):
            fields = [polarity*int(f) for f in row]
            out = [offer(tag, f) for f in fields]
            back = [offer(tag, f, True) for f, _ in out[::-1]]
            if fields != [f for f, _ in back[::-1]] or sum(w for _, w in out+back):
                raise ArithmeticError("Return changed the account")
            side.append(2*sum(w for _, w in out))
            budget.append(2*sum(max(w, 0) for _, w in out+back))
        costs.append(side)
        supplied.append(budget)
    return np.array(costs), np.array(supplied)


@lru_cache(maxsize=None)
def pulse(tag, f, steps=EXPOSURE):
    """Check both releases, including switch work before the final sharp reading."""
    if tag not in (4, 5) or f not in (-3, 3) or steps < 1:
        raise ValueError("Unsupported pulse")
    new, price = offer(tag, f)
    g, h = pi/4, float(price)/12
    frequency = sqrt(g*g+h*h)
    expected = (g*sin(steps*frequency)/frequency)**2
    for word, field, sign in (((tag, 0), f, 1), ((0, tag), new, -1)):
        sector = law.Sector([(0, 1)], dict(enumerate(word)), [field])
        target = (word[::-1], (field-sign*law.Q[tag],))
        read = law.distribution(law.release(law.launch(word, [field]), [(0, 1)], steps))
        p = read[target]
        if set(read) != {target, (word, (field,))} or abs(p-expected) > 2e-13:
            raise ArithmeticError("Wrong return law")
        start = sector.work(sector.launch(), [0])
        stop = sector.work(sector.evolve(steps), [0])
        checks = [start["exchange"]-6*g, stop["total"]-start["total"],
                  start["exchange"]-stop["exchange"]-p*sign*float(price)]
        if max(map(abs, checks)) > 2e-11:
            raise ArithmeticError("Switch account failed")
    return p


def controls():
    return {f: dict(charged=pulse(5, f), neutral=pulse(4, f),
                    marked=(1-(1-2*pulse(5, f, 1))**EXPOSURE)/2) for f in (3, -3)}
