"""Certify a positive lower bound without truncating the mobile charge or its field."""

from fractions import Fraction
import json
from math import sqrt

import networkx as nx
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from . import purchases as bu


TICKS = 10**12
QUANTUM = Fraction(1, 108*bu.FINE)


def edge(price_high):
    """Lower bound from a full charge write, using just its static receipt."""
    if price_high <= 0:
        raise ValueError("Nonpositive charge price")
    t = max(Fraction(0), 1-12*QUANTUM*price_high)
    return min((a*b*t*t*TICKS)//(2*(b+a*t)*(24*a+b*t))
               for a, b in ((1, 20), (5, 4)))


def floor(graph, potentials):
    """Propose a positive vector numerically and verify the lower ratio exactly."""
    sites = sorted(graph)
    lap = nx.laplacian_matrix(graph, nodelist=sites)
    matrix = .25*lap + diags([potentials[x]/TICKS for x in sites])
    solve = splu(matrix.tocsc()).solve
    v = np.ones(len(graph))
    for _ in range(48):
        v = solve(v)
        v /= v.max()
    if not np.all((v > 0) & (v <= 1)):
        raise ValueError("Invalid trial")
    # The ground vector in a deep potential can be extremely small far
    # from the minimum. A small positive source keeps the tails resolved.
    proposal = (v @ (matrix @ v))/(v @ v)
    for margin in (1e-6, 1e-4, .01, .1, 1.):
        trial = splu((matrix-diags(np.full(len(sites), (1-margin)*proposal))).tocsc())
        z = trial.solve(np.ones(len(sites)))
        if np.all(np.isfinite(z) & (z > 0)):
            break
    else:
        raise ValueError("No positive witness")
    weight = {x: max(1, round(float(val)*10**14)) for x, val in zip(sites, z/z.max(), strict=True)}
    return min(int(potentials[x])+(TICKS//4)*sum(w-weight[y] for y in graph[x])//w
               for x, w in weight.items())


def bridge_trial(graph, support):
    """Include every omitted hop as a boundary cost. Round the trial, use g < 11/14."""
    sites = sorted(support)
    section = nx.to_numpy_array(graph, nodelist=sites)
    lap = np.diag([graph.degree(x) for x in sites])-section
    z = np.linalg.eigh(lap)[1][:, 0]
    w = {x: int(round(float(t)*10**8)) for x, t in zip(sites, z, strict=True)}
    grad = sum((w.get(x, 0)-w.get(y, 0))**2 for x, y in graph.edges)
    return w, Fraction(11*grad, 14*sum(a*a for a in w.values()))


def register(graph, weights, width, lower, upper, raw):
    """Two credits from one held reference, retaining all rejected switches."""
    low, high = Fraction(1, 500), Fraction(8, 108)
    if not width < low < lower-width < upper+width < high < raw:
        raise ValueError("The two register tests do not separate the prices")
    # Uniform input in the scalar control has mean at most width above the
    # chosen common reference. Reuse the same small trial on both laws.
    overlap = abs(sum(weights.values()))/sqrt(len(graph)*sum(x*x for x in weights.values()))
    scalar = max(0., overlap-sqrt(float(width/low)))**2
    hit = float((high-upper-width)/(high-lower))
    return dict(high_success=hit, scalar_low_success=scalar,
                high_miss=(1-hit)**96, scalar_low_miss=(1-scalar)**32768)


def compare(data):
    graph = data.graph
    onsite = dict.fromkeys(graph, 0)
    for (x, y), (_, high) in data.link.items():
        local = edge(high)
        onsite[x] += local
        onsite[y] += local
    trees = nx.Graph(list(nx.bridges(graph)))
    support = max(nx.connected_components(trees), key=lambda c: (len(c), -min(c)))
    if any(not trees.has_edge(x, y) for x, y in graph.subgraph(support).edges):
        raise ValueError("Trial support can wind")
    for x, y in trees.edges:
        if edge(data.link[min(x, y), max(x, y)][1]):
            raise ValueError("The bridge control cannot incur a transverse penalty")
    lower = floor(graph, onsite)
    weights, upper = bridge_trial(graph, support)
    if not 0 < lower/TICKS < upper:
        raise ValueError("The mobile interval is unresolved")
    parks = []
    for park in data.parks:
        costs = data.held[park]
        cheapest = min(b for a, b in costs.values())
        expensive = max(b for a, b in costs.values())
        width = max(b-a for a, b in costs.values())
        unpaid = {x: onsite[x]+max(0, ((a-cheapest)*QUANTUM*TICKS)//1)
                  for x, (a, _) in costs.items()}
        natural = floor(graph, unpaid)
        parks.append(dict(park=park, max_steps=data.depths[park],
                          cheapest_ceiling=float(cheapest*QUANTUM),
                          balance_level=float(expensive*QUANTUM),
                          width=float(width*QUANTUM),
                          credit=register(graph, weights, width*QUANTUM,
                                          Fraction(lower, TICKS), upper, Fraction(natural, TICKS)),
                          raw_floor=natural/TICKS))
    visits = len(data.link)+sum(data.depths.values())*len(graph)
    miss = visits*(1-bu.WEIGHT)**bu.TRIALS
    return dict(manifest_sha256=bu.bath.source.waves.step.PIN, active=len(graph),
                links=len(data.link), bridges=trees.number_of_edges(),
                trial=weights, bare_sites=sum(k == 0 for k in onsite.values()),
                failure_ceiling=miss, parks=parks,
                lower=lower/TICKS, upper=float(upper))


if __name__ == "__main__":
    print(json.dumps(compare(bu.acquire()), indent=2, allow_nan=False))
