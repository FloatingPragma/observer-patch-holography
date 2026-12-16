"""Reconstruct the unit tree and branch turns using only receiver ordinals."""

from itertools import combinations, pairwise, permutations
from math import hypot, sin
from operator import index

import networkx as nx


def distance(first):
    names = sorted({v for pair in first for v in pair})
    if len(names) < 2 or set(first) != set(permutations(names, 2)):
        raise ValueError("Supply the complete set of directed leaf readings")
    d = {(a, a): 0 for a in names}
    for (a, b), count in first.items():
        if index(count) <= 0:
            raise ValueError("Unresolved receiver")
        d[a, b] = count+first[b, a]-1
    return names, d


def reconstruct(first):
    names, d = distance(first)
    tree = nx.Graph()
    leaves = {a: tuple(d[a, k] for k in names) for a in names}
    for a, b in combinations(names, 2):
        length = d[a, b]
        path = (tuple(max(d[a, k]-j, d[b, k]-length+j) for k in names)
                for j in range(length+1))
        tree.add_edges_from(pairwise(path))
    if (not nx.is_tree(tree) or max(dict(tree.degree()).values()) > 3 or
            {v for v in tree if tree.degree(v) == 1} != set(leaves.values())):
        raise ValueError("No compatible unit tree")
    for a, start in leaves.items():
        lengths = nx.single_source_shortest_path_length(tree, start)
        if any(lengths[target] != d[a, b] for b, target in leaves.items()):
            raise ValueError("Incompatible leaf distances")
    return tree, leaves


def waits(first):
    tree, leaves = reconstruct(first)
    result = {}
    for a, b in first:
        path = nx.shortest_path(tree, leaves[a], leaves[b])
        stays = 0
        for i, v in enumerate(path[1:-1], 1):
            if tree.degree(v) == 2:
                continue
            # Any leaf in the third branch must report the same cyclic order.
            turns = set()
            for c, leaf in leaves.items():
                if c in (a, b) or nx.shortest_path(tree, v, leaf)[1] in (path[i-1], path[i+1]):
                    continue
                turns.add(first[a, b]+first[b, c]+first[c, a]
                          -first[b, a]-first[c, b]-first[a, c])
            if turns not in ({1}, {-1}):
                raise ValueError("Inconsistent branch orientation")
            stays += int(turns == {1})
        result[a, b] = len(path)-1, stays
    return result


def exchange(rate, difference):
    frequency = hypot(rate, difference/2)
    return (rate*sin(frequency)/frequency)**2


def predict(first, transfer):
    return {pair: transfer**length*(1-transfer)**stays
            for pair, (length, stays) in waits(first).items()}
