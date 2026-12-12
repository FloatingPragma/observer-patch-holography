"""Optimize unknown minority and three locally uniform connected triples."""

from itertools import combinations, product

import networkx as nx
import numpy as np

from ..released_field.complete_sphere import require

SCALE = 10**9


def exact_price(m, s, groups, probe):
    # The minority group is always first. Reconstruct all 27 local records.
    cost = 0
    for indices in product(range(3), repeat=3):
        colours = []
        lower = [probe] if s else []
        for k, trio in enumerate(groups):
            weak = trio[indices[k]]
            if (k == 0) == bool(s):
                lower.append(weak)
            colours.extend(x for x in trio if x != weak)
        cost += m.work((tuple(colours), tuple(lower)))
    return cost / 27


def price_triples(g, m, s, probe):
    triples = sorted(
        set(
            tuple(sorted((a, b, c)))
            for a in g
            for b, c in combinations(g[a], 2)
            if probe not in (a, b, c)
        )
    )
    # Bound coefficients against independently repriced exact finalists.
    idx = np.array(triples)
    a, b, c = idx.T
    d = m.exact.diagonal()
    R = np.array(
        (d[:, None] + d[None, :] - 2 * m.exact) * SCALE // m.den, dtype=np.int64
    )
    require(R.max() < 6 * SCALE and R.min() == 0, "integer range")
    local = R[a, b] + R[b, c] + R[c, a]
    pair = sum(R[x[:, None], y[None, :]] for x, y in product(idx.T, repeat=2))
    ext = sum(R[x, probe] for x in idx.T)
    contacts = nx.to_numpy_array(g, nodelist=range(80), dtype=np.int64)
    adjacent = (
        sum(contacts[x[:, None], y[None, :]] for x, y in product(idx.T, repeat=2)) > 0
    )
    distinct = sum(x[:, None] == y[None, :] for x, y in product(idx.T, repeat=2)) == 0

    # Scale work by 9*18. Totals are raw thirds rounded once per resistance.
    def own(z):
        return (15 if z == -1 else -3) * local + 9 * s * z * ext

    minor, common = (-1, 2) if s else (2, -1)
    usual = own(common)
    unique = own(minor)
    shared = usual[:, None] + usual[None, :] - common**2 * pair
    left, right = np.nonzero(np.triu(distinct, 1))
    bins = {}
    for kind in ("joined", "split", "three"):
        smallest = 2**62
        candidates = []
        count = 0
        for k in range(len(idx)):
            edges = (
                adjacent[k, left].astype(int)
                + adjacent[k, right]
                + adjacent[left, right]
            )
            keep = distinct[k, left] & distinct[k, right]
            keep &= {"joined": edges >= 2, "split": edges < 2, "three": edges == 0}[
                kind
            ]
            if not keep.any():
                continue
            i, j = left[keep], right[keep]
            count += len(i)
            estimate = (
                unique[k] + shared[i, j] - minor * common * (pair[k, i] + pair[k, j])
            )
            low = int(estimate.min())
            smallest = min(smallest, low)
            # 45 resistances with coefficients of magnitude at most 18.
            # Keep a two-sided enclosure of radius 810 per placement.
            for t in np.flatnonzero(estimate <= smallest + 1620):
                candidates.append((int(estimate[t]), k, int(i[t]), int(j[t])))
        finalists = []
        for n, *ranks in candidates:
            if n > smallest + 1620:
                continue
            groups = [triples[i] for i in ranks]
            value = exact_price(m, s, groups, probe)
            require(abs(value * (162 * SCALE) - n) <= 810, "coefficient error")
            components = nx.number_connected_components(g.subgraph(sum(groups, ())))
            require(
                {
                    "joined": components == 1,
                    "split": components > 1,
                    "three": components == 3,
                }[kind],
                "contact error",
            )
            finalists.append((value, groups, components))
        optimum, groups, components = min(finalists)
        bins[kind] = dict(
            count=count,
            work=str(optimum),
            groups=groups,
            components=components,
            exact_finalists=len(finalists),
        )
    return dict(connected_triples=len(triples), **bins)
