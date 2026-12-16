"""Use two opposite circulations on a waiting link in the registered v4 pair."""

from itertools import combinations, pairwise
import json

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ......dynamics import PHASE_DENOMINATOR, RATE
from ......openwave.row_23 import pair_kick

DOSE = 18
DURATION = range(1, 9)


def wiring():
    links = pair_kick.c.waves.wiring(False)
    sector, pairs, fixed = pair_kick.guide(links, 0)
    graph = nx.Graph(sorted(links))
    graph.remove_edges_from(pair_kick.EDGES)
    outside = {(i, j): v for i, j, v in fixed}
    routes = {}
    for edge in (pair_kick.EDGES[0], pair_kick.EDGES[-1]):
        a, b = edge
        loop = [a]+nx.shortest_path(graph, b, a)
        frozen = [outside.get((i, j), -outside.get((j, i), 0)) for i, j in pairwise(loop[1:])]
        routes[sector.edges.index(edge)] = (loop, np.array(frozen))
    return sector, pairs, routes


def extra(price, flat):
    """The periodic subtraction keeps an added circulation of 18 visible."""
    energy = price**2
    if flat:
        energy = energy+9-((price+9) % 18-9)**2
    return energy/PHASE_DENOMINATOR


def visit(sector, layer, flat=False, independent=False, pulse=None):
    """Compare one matching. A pulse adds a loop only for this visit."""
    h = sector._generator(layer)-np.diag(sector.electric)
    flux = np.array(sector.fluxes)
    if independent:
        for i in layer:
            a, b = sector.edges[i]
            together = [(w[sector.owners.index(a)] == w[sector.owners.index(b)] == 5)
                        for w in sector.words]
            h += 2*RATE*np.diag(together)
    outside = 0.
    if pulse is not None:
        cut, frozen, sign = pulse
        if cut in layer:
            raise ValueError("A waiting link is required")
        flux[:, cut] += sign*DOSE
        outside = (extra(frozen+sign*DOSE, flat)-extra(frozen, flat)).sum()
    return expm(-1j*(h+np.diag(extra(flux, flat).sum(axis=1))+outside*np.eye(len(h))))


def maximum(values, pairs):
    """All differences of two sums with precisely the same four launch marks."""
    index = {x: j for j, x in enumerate(pairs)}
    best = -1.
    for a, b, c, d in combinations(range(len(pair_kick.PATH)), 4):
        options = [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]
        totals = [values[index[i]]+values[index[j]] for i, j in options]
        spread = float(max(totals)-min(totals))
        if spread > best+1e-12:
            best = spread
            witness = options[np.argmax(totals)]+options[np.argmin(totals)]
    return dict(spread=best, witness=witness)


def measure(sector, pairs, cut, frozen, flat, independent):
    a, b = sector.layers
    move = visit(sector, a, flat, independent)
    wait = visit(sector, b, flat, independent)
    bridge = sector.edges[cut]
    end = next(h for h in bridge if h in (pair_kick.PATH[0], pair_kick.PATH[-1]))
    occupied = np.array([w[sector.owners.index(end)] == 5 for w in sector.words])
    arms = [visit(sector, b, flat, independent, (cut, frozen, sign)) for sign in (-1, 1)]
    sweep = move @ wait
    middle = move
    readings = []
    for n in DURATION:
        first, second = arms
        dark = (second @ middle @ first-first @ middle @ second)/2
        flip = np.sum(abs(dark)**2, axis=0)
        changed = flip/np.sin(2*DOSE*3/PHASE_DENOMINATOR)**2
        seen = np.where(occupied, 1-changed, changed)
        actual = occupied @ abs(middle @ wait)**2
        check = maximum(seen, pairs)
        readings.append(dict(delay=2*n, **check, error=float(max(abs(seen-actual)))))
        middle = sweep @ middle
    return end, readings


def run():
    sector, pairs, routes = wiring()
    out = {}
    for cut, (loop, frozen) in routes.items():
        data = dict(loop=loop)
        for name, flat, independent in (("native", False, False), ("electric_flat", True, False),
                                        ("contact_corrected", False, True), ("both", True, True)):
            end, data[name] = measure(sector, pairs, cut, frozen, flat, independent)
        out[str(end)] = data
    return out


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
