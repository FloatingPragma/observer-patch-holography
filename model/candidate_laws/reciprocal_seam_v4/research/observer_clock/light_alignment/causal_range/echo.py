"""Distinguish addresses by a return to one fixed observer on each tied tree."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ..... import dynamics


STOPS = 24


def traces(edges, source, targets, turn=(-1, 0, 1), stride=1):
    """Exact numerators for no mark and every fixed mark. Denominator (2*d²)**n."""
    x, y, d = turn
    if d < 1 or x*x+y*y != d*d or stride < 1:
        raise ValueError("Need a unit mirror phase")
    nodes = set().union(*edges)
    if source not in nodes or set(targets) != nodes-{source}:
        raise ValueError("Check launch and target addresses")
    sector = dynamics.Sector(edges, {x: 4 if x == source else 0 for x in nodes},
                             [0]*len(edges))
    if np.any(sector.electric) or len(sector.words) != len(nodes):
        raise ValueError("Need one neutral colour and no field cost")
    # Columns are separate experiments. No observer reads the mark during flight.
    steps = [expm(-1j*sector._generator(active)) for active in sector.layers]
    order = [sector.owners[word.index(4)] for word in sector.words]
    index = {x: k for k, x in enumerate(order)}
    mark = [index[t] for t in targets], np.arange(1, len(targets)+1)
    u = np.full((len(order), len(targets)+1), d, dtype=object)
    v = np.zeros_like(u)
    u[mark], v[mark] = x, y
    phase = (u.astype(float)+1j*v.astype(float))/d
    real = np.zeros_like(u)
    real[index[source]] = 1
    imag = np.zeros_like(real)
    native = real.astype(complex)
    rates = []
    for n in range(1, STOPS+1):
        layer = (n-1) % len(steps)
        enabled = (n-1) % stride == 0
        native = steps[layer] @ native
        if enabled:
            native *= phase
        perm = list(range(len(order)))
        for k in sector.layers[layer]:
            a, b = edges[k]
            perm[index[a]], perm[index[b]] = index[b], index[a]
        # Multiply by I+i Swap. A wait multiplies both components by 1+i.
        a, b = real-imag[perm], imag+real[perm]
        if enabled:
            real, imag = u*a-v*b, u*b+v*a
        else:
            real, imag = d*a, d*b
        p = real**2+imag**2
        scale = (2*d*d)**n
        if not np.all(p.sum(axis=0) == scale):
            raise ValueError("Lost probability")
        np.testing.assert_allclose((p/scale).astype(float), abs(native)**2, atol=1e-13, rtol=0)
        rates.append(p[index[source]])
    answer = np.array(rates).T
    blank = abs(sector.evolve(STOPS)[index[source]])**2
    np.testing.assert_allclose(answer[0, -1]/scale, blank, atol=1e-13, rtol=0)
    return answer


def families(sites, scores):
    groups = defaultdict(list)
    for address, values in zip(sites, scores, strict=True):
        groups[tuple(values)].append(address)
    return [row for row in groups.values() if len(row) > 1]


def survey(live, data, chart, pulse, electric, turn=(-1, 0, 1), stride=1):
    sites = sorted(live)
    groups = families(sites, np.column_stack((pulse.points, electric)))
    priority = {pair: k for k, pair in enumerate(chart.seams)}
    face = pulse.incidence[data.index].tocsr()
    visible = {sites[x] for edge, count in zip(data.edges, np.diff(face.indptr), strict=True)
               if count for x in edge}
    if set(live)-visible != set().union(*groups)-visible:
        raise ValueError("Missing silent addresses")
    first, resolved, gaps, tied = Counter(), Counter(), [], []
    example = None
    for row in groups:
        root, = visible.intersection(row)
        source = min(nx.node_boundary(live, row))
        tree = live.subgraph([source]+row)
        if not nx.is_tree(tree) or not tree.has_edge(root, source):
            raise ValueError("Check enrolled tree")
        edges = sorted((tuple(sorted(e)) for e in tree.edges), key=priority.__getitem__)
        blank, *returns = traces(edges, source, row, turn, stride)
        delays = []
        for trace in returns:
            changes = np.flatnonzero(trace != blank)
            delays.append(int(changes[0]+1) if changes.size else None)
        first.update(t or 0 for t in delays)
        for i, j in combinations(range(len(row)), 2):
            diff = abs(returns[i]-returns[j])
            stops = np.flatnonzero(diff)
            if not stops.size:
                tied.append((row[i], row[j]))
                continue
            resolved["trace"] += 1
            resolved["delay"] += int(delays[i] != delays[j])
            gaps.append(max(z/(2*turn[2]**2)**n for n, z in enumerate(diff, 1)))
            if example is None or len(row) > len(example["targets"]):
                example = dict(source=source, edges=edges, targets=row, delays=delays)
    return dict(pulse=sum(comb(len(g), 2) for g in families(sites, pulse.points)),
                electric=sum(comb(len(g), 2) for g in families(sites, electric)),
                common=sum(comb(len(g), 2) for g in groups), groups=len(groups),
                silent=len(live)-len(visible), stops=STOPS, first=dict(first),
                resolved=dict(resolved), tied=tied, least_gap=min(gaps, default=0), example=example)
