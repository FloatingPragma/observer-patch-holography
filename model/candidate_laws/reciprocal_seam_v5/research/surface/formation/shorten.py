"""Fresh fair offers at the ends of trails containing a residual double."""

from collections import Counter, defaultdict
from math import sqrt

import networkx as nx
import numpy as np

from .... import dynamics as law
from .. import leaves
from . import terminal, trails


def prepare(h, j):
    """Offer one incident move to each double. Each selected offer is made once."""
    path = h.paths[j]
    edges = [(h.visits[k].left, h.visits[k].right) for k in path]
    tree = nx.Graph(edges)
    owners = sorted(tree)
    ends = h.ends[j]
    cuts = {}
    for site in owners:
        if h.final[site] != 6:
            continue
        choices = sorted(set(tree[site]) & ends)
        if not choices:
            raise ValueError("Double without a neighbouring member")
        cuts[choices[0]] = site
    if not cuts or not nx.is_tree(tree):
        raise ValueError("Check shortened path")
    active = [k for k, (a, b) in enumerate(edges)
              if cuts.get(a) == b or cuts.get(b) == a]
    if len(cuts) != len(active):
        raise ValueError("Check disjoint offers")
    other, field = trails.replay(h, j)
    state = {(tuple(word[v] for v in owners), tuple(flux[k] for k in path), ()): amp
             for (word, flux), amp in zip(((h.final, h.fields), (other, field)),
                                          (1/sqrt(2), -1/sqrt(2)), strict=True)}
    start = sum(abs(z)**2*sum(x*x for x in f) for (_, f, _), z in state.items())/18
    for k in active:
        a, b = edges[k]
        state = law.visit(state, (owners.index(a), owners.index(b), k))
    keep = [k for k in range(len(edges)) if k not in active]
    retained = [v for v in owners if v not in cuts]
    pass_rows = []
    failed = defaultdict(float)
    paid = 0.
    for (word, f, tape), z in state.items():
        paid += abs(z)**2*sum(x*x for x in f)/18
        if not all(word[owners.index(v)] == 6 for v in cuts):
            failed[tape] += abs(z)**2
            continue
        restricted = tuple(word[owners.index(v)] for v in retained)
        pass_rows.append((restricted, tuple(f[k] for k in keep),
                          tuple(f[k] for k in active), tape, z))
    p = sum(abs(r[-1])**2 for r in pass_rows)
    if abs(p-2**(-len(cuts))) > 1e-12 or abs(p+sum(failed.values())-1) > 1e-12:
        raise ArithmeticError("Unaccounted refusal")
    one, two = pass_rows
    if one[2:4] != two[2:4] or abs(one[-1]+two[-1]) > 1e-12:
        raise ArithmeticError("Cut leaks orientation")
    sector = law.Sector([edges[k] for k in keep], dict(zip(retained, one[0], strict=True)), one[1])
    index = sector.words.index(two[0])
    if not index or sector.fluxes[index] != two[1]:
        raise ArithmeticError("Not a common exterior")
    return sector, index, 2**(-len(cuts)), paid-start


def observe(level):
    h = trails.history(level)
    outcomes = Counter()
    readings = []
    for j in h.paths:
        if not isinstance(terminal.sample(h, j), str):
            continue
        sector, index, p, paid = prepare(h, j)
        outcomes[p] += 1
        graph = nx.Graph(list(sector.edges))
        comparisons = []
        for v in sorted(x for x in graph if graph.degree(x) == 1):
            means = terminal.probabilities(sector, index, v, 8)
            rng = np.random.default_rng([2026120113, level, 59, j, v])
            # Joint counts per attempt, no charge reading assigned to a refusal.
            channels = np.column_stack((p*means, p*(1-means), np.full(len(means), 1-p)))
            # The two arms have separate trials, with the same predicted success rate.
            for arm in (0, 1):
                for i, row in enumerate(channels):
                    rates = row[[arm, arm+2, 4]]
                    draw = rng.multinomial(leaves.TRIALS, rates)/leaves.TRIALS
                    if max(abs(draw-rates)) > leaves.RADIUS:
                        raise ArithmeticError("Frequency intervals")
                    channels[i, arm] = draw[0]
            comparisons.append(float(max(abs(channels[:, 0]-channels[:, 1]))))
        if max(comparisons) <= 2*leaves.RADIUS:
            raise ArithmeticError("Unresolved interference on shorter trail")
        readings.append((max(comparisons), j, paid, list(sector.owners)))
    return dict(level=level, outcomes=dict(outcomes), smallest=min(readings, default=None),
                total_paid=sum(r[2] for r in readings))


if __name__ == "__main__":
    for size in range(1, 5):
        print(observe(size), flush=True)
