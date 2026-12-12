"""Could a 72 degree turn act on the entire fixed-charge measurement code?"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import lcm
import networkx as nx
import numpy as np


def pair_data(words, columns):
    """Compute the joint Pauli tensor by real integer contractions in the dressed basis."""
    n = len(words[0])
    assert all(len(w) == n for w in words)
    assert all(set(w).issubset({4, 5}) for w in words)
    norms = np.diag(columns.T @ columns)
    assert np.array_equal(columns.T @ columns, np.diag(norms))
    common = lcm(*map(int, norms))
    projector = columns @ np.diag(common // norms) @ columns.T
    assert np.array_equal(projector @ projector, common * projector)
    trace = int(np.trace(projector))
    support = np.flatnonzero(np.diag(projector))
    assert len({words[k].count(5) for k in support}) == 1
    graph = nx.from_numpy_array(projector[np.ix_(support, support)])
    assert nx.is_connected(graph)
    arrays = {}
    # One factor of Y is imaginary. Its antisymmetric entries cancel for
    # a real projector. A single flip leaves the occupied charge sector.
    for a, b in combinations(range(n), 2):
        xx = yy = zz = 0
        for k, w in enumerate(words):
            z = 1 if w[a] == w[b] else -1
            zz += z * int(projector[k, k])
            if w[a] == w[b]:
                continue
            after = list(w)
            after[a], after[b] = w[b], w[a]
            entry = int(projector[k, words.index(tuple(after))])
            xx += entry
            yy -= z * entry
        assert xx == yy == zz
        arrays[a, b] = Fraction(zz, trace)
    links = nx.Graph()
    links.add_nodes_from(range(n))
    links.add_edges_from([edge for edge, c in arrays.items() if c])
    assert nx.is_connected(links)
    return arrays, projector[np.ix_(support, support)]


def ray_blocks(projector):
    """A monomial symmetry preserves both diagonal weights and absolute overlaps."""
    sizes = []
    for weight in sorted(set(np.diag(projector))):
        remaining = set(np.flatnonzero(np.diag(projector) == weight))
        rays, multiplicities = [], []
        while remaining:
            first = min(remaining)
            identical = {j for j in remaining if abs(projector[first, j]) == weight}
            assert 1 <= len(identical) <= 2
            for j in identical:
                assert np.array_equal(abs(projector[first]), abs(projector[j]))
            rays.append(first)
            multiplicities.append(len(identical))
            remaining -= identical
        # A permutation preserving a perfect matching permutes whole pairs
        # and can independently exchange their ends. Neither step has order 5.
        exceptional = None
        if len(rays) >= 5:
            cross = abs(projector[np.ix_(rays, rays)])
            histogram = Counter(map(int, cross[0, 1:]))
            if sorted(histogram.values()) == [1, 4]:
                exceptional = next(k for k, v in histogram.items() if v == 1)
                assert all(sum(row == exceptional) == 1 for row in cross)
            else:
                # The relay reader has two disjoint triangles at the first
                # weight and three disjoint squares at the second. The
                # largest off-diagonal overlap is invariant under any turn.
                exceptional = max(histogram)
                graph = nx.from_numpy_array(cross == exceptional)
                assert all(d == 2 for _, d in graph.degree())
                cycles = sorted(map(len, nx.connected_components(graph)))
                assert (cycles == [3, 3] and max(multiplicities) <= 2) or (
                    cycles == [4, 4, 4] and max(multiplicities) == 1
                )
                sizes.append(
                    {
                        "diagonal_weight_in_integer_units": int(weight),
                        "ray_count": len(rays),
                        "words_per_ray": multiplicities,
                        "largest_off_diagonal_magnitude": exceptional,
                        "cycle_lengths_at_this_magnitude": cycles,
                    }
                )
                continue
        sizes.append(
            {
                "diagonal_weight_in_integer_units": int(weight),
                "ray_count": len(rays),
                "words_per_ray": multiplicities,
                "matched_partner_overlap_magnitude": exceptional,
            }
        )
    return sizes


def permutation_order(p):
    unseen = set(range(len(p)))
    order = 1
    while unseen:
        current = min(unseen)
        size = 0
        while current in unseen:
            unseen.remove(current)
            current = p[current]
            size += 1
        order = lcm(order, size)
    return order


def symmetry_bound(words, columns):
    arrays, projector = pair_data(words, columns)
    n = len(words[0])
    orders = Counter()
    for perm in permutations(range(n)):
        if all(
            arrays[tuple(sorted((perm[i], perm[j])))] == c
            for (i, j), c in arrays.items()
        ):
            orders[permutation_order(perm)] += 1
    assert all(order % 5 for order in orders)
    return {
        "scalar_pair_tensor": [[i, j, str(c)] for (i, j), c in arrays.items()],
        "nonzero_pair_graph_connected": True,
        "connected_projector_support_words": len(projector),
        "monomial_blocks": ray_blocks(projector),
        "charge_correlation_automorphism_order": sum(orders.values()),
        "automorphisms_by_cycle_order": dict(sorted(orders.items())),
        "orders_divisible_by_five": 0,
    }
