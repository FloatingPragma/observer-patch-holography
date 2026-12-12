"""Independent centre from the same complete displacement work."""

from fractions import Fraction as F

import networkx as nx
import numpy as np

from ...row_13.contrast_floor.measure import root
from ...row_13.released_field.complete_sphere import require


def corners(nb, g, c):
    # Cross-check against the actual directed corner orbits of this chart.
    darts = nx.Graph()
    for u, row in enumerate(nb):
        for v in row:
            darts.add_edge((u, v), (v, nb[v][(nb[v].index(u) + 1) % 3]))
            if v not in g[u]:
                darts.add_edge((u, v), (v, u))
    T = np.zeros((len(g), len(c.area)), dtype=int)
    for j, group in enumerate(nx.connected_components(darts)):
        for u, _ in group:
            T[u, j] += 1
    require(
        np.all(T.sum(1) == 3)
        and np.array_equal(T.sum(0), 6 * c.area)
        and np.array_equal(T.T @ T + 2 * c.C.T @ c.C, np.diag(18 * c.area)),
        "Owner and face incidence",
    )
    return T


def ledger(c, T, E, B):
    effective = E - (B @ c.C.T) * F(1, 6)
    price = (
        (effective**2 @ abs(c.D.T)) * F(1, 2) + (B**2 @ T.T) * F(1, 8) + (B @ T.T) ** 2 * F(1, 72)
    )
    raw = (E**2).sum(1) + (B**2 @ c.area) - ((E @ c.C) * B).sum(1) * F(1, 3)
    require(
        np.array_equal(price.sum(1), raw) and price.min() >= 0,
        "Full conserved face and link work",
    )
    return price


def centres(sites, q, c, T, E, B, gradient, excess, distance):
    core = sites[:-1]
    squared = distance[core] ** 2
    rings = distance[np.ix_(core, core)]
    require(not q[:, :-1].sum(0).any(), "Independent copy at every aperture")

    def profile(candidates):
        readings = [
            sum(
                (
                    F(int(np.sum(q[h, :-1][rings[i] == r])), 3 * len(choices))
                    for h, choices in enumerate(candidates)
                    for i in choices
                ),
                F(),
            )
            / 81
            for r in range(int(rings.max()) + 1)
        ]
        require(sum(readings) == 0, "Neutral total")
        return {"charge_by_ring": readings, "through_one": sum(readings[:2])}

    def winners(prices):
        return [[int(i) for i in np.flatnonzero(row == min(row))] for row in prices @ squared.T]

    first = ledger(c, T, E, B)
    B1 = B - (E @ c.C) / (3 * c.area)
    E1 = E + (B1 @ c.C.T) * F(1, 3)
    after = ledger(c, T, E1, B1)
    require(
        np.array_equal(first.sum(1), after.sum(1)) and np.array_equal(E @ c.D.T, E1 @ c.D.T),
        "One free comparison",
    )
    initial, later = winners(first), winners(after)

    # The difference of squared ranges is a diagonal weight in the ledger.
    # Bound the term linear in the unknown transverse electric shift by
    # Cauchy, and bound every remaining square by the largest coefficient.
    edge_weights = (squared @ abs(c.D)) * F(1, 2)
    base = gradient**2 @ edge_weights.T
    eligible, intervals = [], []
    for h, row in enumerate(base):
        best = int(row.argmin())
        possible = []
        for j in range(len(core)):
            delta = edge_weights[j] - edge_weights[best]
            cross = 2 * root(sum((delta * gradient[h]) ** 2) * excess[h], up=True)
            rest = int(max(abs(squared[j] - squared[best]))) * excess[h]
            if row[j] - row[best] <= cross + rest:
                possible.append(j)
        require(set(initial[h] + later[h]).issubset(possible), "Centroid enclosure")
        eligible.append(possible)
        enclosed = [int(np.sum(q[h, :-1][rings[i] <= 1])) for i in possible]
        intervals.append([min(enclosed), max(enclosed)])

    return {
        "converted_lower": profile([np.flatnonzero(row == -3) for row in q]),
        "initial_energy_centre": profile(initial),
        "after_one_comparison": profile(later),
        "initial_centres": [[core[i] for i in xs] for xs in initial],
        "changed_after_one": sum(xs != ys for xs, ys in zip(initial, later, strict=True)),
        "certified_unique_for_all_waits": sum(len(xs) == 1 for xs in eligible),
        "all_wait_candidates": [[core[i] for i in xs] for xs in eligible],
        "all_wait_through_one": [F(sum(col), 243) for col in zip(*intervals, strict=True)],
    }
