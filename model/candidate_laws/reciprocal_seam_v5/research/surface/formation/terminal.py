"""Examine the strict sign at the actual terminal addresses on a fresh replica."""

from collections import Counter
from math import sqrt

import networkx as nx
import numpy as np

from .... import dynamics as law
from .. import leaves
from . import recovery, trails


def sample(h, j):
    path = h.paths[j]
    edges = tuple((h.visits[k].left, h.visits[k].right) for k in path)
    tree = nx.Graph(list(edges))
    if not nx.is_tree(tree) or max(dict(tree.degree()).values()) > 3:
        return "outside tree domain"
    owners = sorted(tree)
    if any(h.final[v] == 6 for v in owners):
        return "double"
    if {a for a in tree if tree.degree(a) == 1} != h.ends[j]:
        raise ArithmeticError("Check endpoint clocks")
    labels = {a: h.final[a] for a in owners}
    sector = law.Sector(edges, labels, [h.fields[k] for k in path])
    other, field = trails.replay(h, j)
    index = sector.words.index(tuple(other[v] for v in owners))
    if sector.fluxes[index] != tuple(field[k] for k in path):
        raise ArithmeticError("Exterior or transported field mismatch")
    return sector, index


def probabilities(sector, index, receiver, count):
    """Terminal lower probability and the result of marking one differing link."""
    slot = sector.owners.index(receiver)
    layer, = (i for i, group in enumerate(sector.layers)
              if any(receiver in sector.edges[k] for k in group))
    selected = np.array([w[slot] == 5 for w in sector.words])
    left, right = np.eye(len(sector.words))[[0, index]]
    readings = []
    for t in range(count):
        stop = t*len(sector.layers)+layer+1
        a, b = [sector.evolve(stop, v)[selected] for v in (left, right)]
        marked = (np.vdot(a, a).real+np.vdot(b, b).real)/2
        readings.append([marked-np.vdot(a, b).real, marked])
    return np.array(readings)


def independent(sector, index, receiver, count):
    """Build the two joint alternatives explicitly and evolve the retained tapes."""
    layer, = (i for i, group in enumerate(sector.layers)
              if any(receiver in sector.edges[k] for k in group))
    stop = (count-1)*len(sector.layers)+layer+1
    readings = []
    for mark in (False, True):
        # The common fixed past is suppressed in both keys.
        state = {(sector.words[k], sector.fluxes[k], (k,) if mark else ()): sign/sqrt(2)
                 for k, sign in ((0, 1), (index, -1))}
        out = law.distribution(law.release(state, sector.edges, stop))
        p = sum(prob for (word, _), prob in out.items() if word[sector.owners.index(receiver)] == 5)
        readings.append(p)
    return readings


def observe(level):
    h = trails.history(level)
    verdicts = Counter()
    strongest = []
    frequencies = 0
    for j in h.paths:
        trial = sample(h, j)
        if isinstance(trial, str):
            verdicts[trial] += 1
            continue
        sector, index = trial
        observed = []
        for v in sorted(h.ends[j]):
            raw = probabilities(sector, index, v, 8)
            rng = np.random.default_rng([2026120113, level, 58, j, v])
            counts = recovery.sample(rng, raw)
            frequencies += counts.size
            if np.max(abs(counts-raw)) > leaves.RADIUS:
                raise ArithmeticError("Count intervals")
            k = int(np.argmax(abs(counts[:, 0]-counts[:, 1])))
            if np.max(abs(independent(sector, index, v, k+1)-raw[k])) > 2e-11:
                raise ArithmeticError("Interference disagreement")
            observed.append((float(abs(counts[k, 0]-counts[k, 1])), v, k+1,
                             tuple(h.paths[j]), counts[k].tolist()))
        largest = max(observed)
        status = "resolved" if largest[0] > 2*leaves.RADIUS else "tied"
        verdicts[status] += 1
        strongest.append(largest)
    return dict(level=level, outcomes=dict(verdicts), frequencies=frequencies,
                smallest=min(strongest), largest=max(strongest))


if __name__ == "__main__":
    for size in range(1, 5):
        print(observe(size), flush=True)
